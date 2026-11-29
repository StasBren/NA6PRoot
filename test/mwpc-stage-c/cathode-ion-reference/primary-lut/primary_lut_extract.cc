// Read-only extraction of per-primary avalanche records from archived 2100 V muons (input of the primary LUT).
//
//   primary_lut_extract --batch LIST.txt OUTDIR --sealed SEALED.csv [--keep-going]
//
// LIST.txt   lines "EVENT_ID PATH/ion_births.root" (as k2a_inventory.py events_nonsealed.txt); EVENT_ID = muon_NNNN
// SEALED.csv sealed_validation20.csv; ONLY its "index" column is read. Any LIST entry whose slot NNNN is in it is refused
//            before any of its files is opened (the whole batch stops: the list itself is wrong).
// OUTDIR     new directory (refuses to overwrite). Per event:
//              EVENT_ID.primaries.csv  one row per (primary, cloud), and one row with n_clouds = 0 per primary without
//                                      ions (PrimaryRecords.hh)
//              EVENT_ID.moments.csv    the event's K2A moments from the SAME BirthMoments::Compute call (identity check
//                                      against the existing p3_birth_moments output; must be byte-identical)
//              EVENT_ID.frame.json     patch_shift_cm, u_in_mm, w_in_mm, base_U, base_V, stereo_tan, strip_pitch_mm
//              EVENT_ID.event.json     crossing_id, channel, station, angles, momentum, primaries, zero-ion primaries
//            batch.json (per event status and timing), and EVENT_ID.error.txt for a failed event with --keep-going.
//
// Reading and validation: the FROZEN archive reader Plane2100Archive.hh unchanged (weights, census, primary
// association), the same muon frame branches and local/physical ion-coordinate check as p3_birth_moments.cc, plus the
// primaries tree (u_patch_cm, v_absolute_cm, w_relative_cm, t_primary_ns, ion_births_exact, collected_electrons,
// cluster_index). No Garfield call, no ion transport, nothing written next to the archives.
#include <TFile.h>
#include <TTree.h>

#include <cctype>
#include <chrono>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <set>
#include <sstream>

#include "BirthMoments.hh"
#include "Plane2100Archive.hh"
#include "PrimaryRecords.hh"

namespace {
using BirthMoments::Require;

std::string JsonStr(const std::string& x) {
  std::string o = "\"";
  for (char c : x) {
    if (c == '"' || c == '\\') { o += '\\'; o += c; }
    else if (static_cast<unsigned char>(c) < 0x20) o += ' ';
    else o += c;
  }
  return o + "\"";
}

template <class T>
void Bind(TTree* t, const char* tree, const char* name, T* x) {
  Require(t->GetBranch(name) != nullptr, std::string("missing branch ") + tree + "." + name);
  Require(t->SetBranchAddress(name, x) >= 0, std::string("bad type of branch ") + tree + "." + name);
}
template <class T>
void Optional(TTree* t, const char* name, T* x) {
  if (t->GetBranch(name) != nullptr) Require(t->SetBranchAddress(name, x) >= 0, std::string("bad type of branch ") + name);
}

std::set<int> SealedSlots(const std::string& path) {
  std::ifstream f(path);
  Require(bool(f), "cannot read sealed list " + path);
  std::string line;
  Require(bool(std::getline(f, line)), "empty sealed list");
  if (!line.empty() && line.back() == '\r') line.pop_back();
  std::vector<std::string> h;
  { std::stringstream s(line); std::string c; while (std::getline(s, c, ',')) h.push_back(c); }
  int col = -1;
  for (std::size_t i = 0; i < h.size(); ++i) if (h[i] == "index") col = int(i);
  Require(col >= 0, "sealed list has no index column");
  std::set<int> out;
  while (std::getline(f, line)) {
    if (!line.empty() && line.back() == '\r') line.pop_back();
    if (line.empty()) continue;
    std::vector<std::string> r; std::stringstream s(line); std::string c;
    while (std::getline(s, c, ',')) r.push_back(c);
    Require(int(r.size()) > col && !r[col].empty(), "short row in sealed list");
    out.insert(std::stoi(r[col]));
  }
  Require(!out.empty(), "sealed list is empty");
  return out;
}

std::string Num(double x) {   // JSON has no NaN: a missing optional branch is written as null
  if (!std::isfinite(x)) return "null";
  std::ostringstream o; o << std::setprecision(17) << x; return o.str();
}

int SlotOf(const std::string& id) {
  const auto p = id.rfind('_');
  Require(p != std::string::npos && p + 1 < id.size(), "event id without _NNNN slot: " + id);
  for (std::size_t i = p + 1; i < id.size(); ++i) Require(std::isdigit(static_cast<unsigned char>(id[i])), "bad slot in " + id);
  return std::stoi(id.substr(p + 1));
}

struct Meta {
  std::string crossing_id, channel, mode;
  int station = -1, det = -1, K = 0, pdg = 0, n_primaries = 0, n_zero = 0;
  double theta_u_deg = NAN, theta_w_deg = NAN, momentum_GeV = NAN, path_length_mm = NAN;
  double v_in_mm = NAN, u_out_mm = NAN, v_out_mm = NAN, w_out_mm = NAN;   // Geant4 gas segment (chamber frame)
  long long n_true = 0, n_saved = 0;
};
struct One { PrimaryRecords::Output out; BirthMoments::Frame frame{}; Meta meta; double readS = 0, buildS = 0; };

One ProcessOne(const std::string& in) {
  using clk = std::chrono::steady_clock;
  One o;
  const auto t0 = clk::now();
  NA60Plane::Archive archive(in);
  Require((archive.mode == "weighted" || archive.mode == "full") && archive.Entries() > 0, "need a complete weighted or full archive");
  std::unique_ptr<TFile> f(TFile::Open(in.c_str(), "READ"));
  Require(f && !f->IsZombie(), "cannot reopen archive");
  auto* mu = dynamic_cast<TTree*>(f->Get("muons"));
  auto* ions = dynamic_cast<TTree*>(f->Get("ions"));
  auto* prim = dynamic_cast<TTree*>(f->Get("primaries"));
  Require(mu && ions && prim && mu->GetEntries() == 1, "missing muons/ions/primaries tree");
  Bind(mu, "muons", "patch_shift_cm", &o.frame.patch_shift_cm);
  Bind(mu, "muons", "u_in_mm", &o.frame.u_in_mm);
  Bind(mu, "muons", "w_in_mm", &o.frame.w_in_mm);
  Optional(mu, "pdg", &o.meta.pdg);
  Optional(mu, "theta_u_deg", &o.meta.theta_u_deg);
  Optional(mu, "theta_w_deg", &o.meta.theta_w_deg);
  Optional(mu, "momentum_GeV", &o.meta.momentum_GeV);
  Optional(mu, "path_length_mm", &o.meta.path_length_mm);
  Optional(mu, "v_in_mm", &o.meta.v_in_mm);
  Optional(mu, "u_out_mm", &o.meta.u_out_mm);
  Optional(mu, "v_out_mm", &o.meta.v_out_mm);
  Optional(mu, "w_out_mm", &o.meta.w_out_mm);
  mu->GetEntry(0);
  o.meta.crossing_id = archive.id; o.meta.channel = archive.source; o.meta.mode = archive.mode;
  o.meta.station = archive.station; o.meta.det = archive.det; o.meta.K = archive.K;
  o.meta.n_true = archive.nTrue; o.meta.n_saved = archive.nSaved;
  // primaries (start point, time, census); Plane2100Archive has already checked index order and success
  int pi = 0, cluster = -1; double pu = 0, pv = 0, pw = 0, pt = 0; long long nEx = 0, ncol = 0;
  Bind(prim, "primaries", "primary_index", &pi);
  Optional(prim, "cluster_index", &cluster);
  Bind(prim, "primaries", "u_patch_cm", &pu); Bind(prim, "primaries", "v_absolute_cm", &pv); Bind(prim, "primaries", "w_relative_cm", &pw);
  Bind(prim, "primaries", "t_primary_ns", &pt); Bind(prim, "primaries", "ion_births_exact", &nEx); Bind(prim, "primaries", "collected_electrons", &ncol);
  std::vector<PrimaryRecords::Primary> prims;
  for (Long64_t j = 0; j < prim->GetEntries(); ++j) {
    prim->GetEntry(j);
    Require(pi == int(j), "primary_index is not the row number");
    PrimaryRecords::Primary p; p.index = pi; p.cluster = cluster; p.u_cm = pu; p.v_cm = pv; p.w_cm = pw; p.t_ns = pt;
    p.n_exact = nEx; p.collected = ncol;
    prims.push_back(p);
    o.meta.n_zero += (nEx == 0);
  }
  o.meta.n_primaries = int(prims.size());
  // births, exactly as p3_birth_moments.cc
  double uCh = 0, wCh = 0;
  Bind(ions, "ions", "u_chamber_cm", &uCh);
  Bind(ions, "ions", "w_chamber_cm", &wCh);
  std::vector<BirthMoments::Birth> births;
  births.reserve(archive.Entries());
  for (long long j = 0; j < archive.Entries(); ++j) {
    const auto b = archive.Get(j);
    Require(ions->GetEntry(j) > 0, "physical ion location row is absent");
    Require(std::abs(uCh - (b.u + o.frame.patch_shift_cm)) < 1e-8 && std::abs(wCh - (b.w + .1 * o.frame.w_in_mm)) < 1e-8,
            "local/physical ion-coordinate mapping failed");
    births.push_back({b.primary, b.u, b.v, b.w, b.t, b.weight});
  }
  archive.CheckComplete();
  const auto t1 = clk::now();
  o.out = PrimaryRecords::Build(prims, births, o.frame);
  Require(std::abs(o.out.moments.weight_sum - double(archive.nTrue)) < 1e-6 * std::max(1., double(archive.nTrue)),
          "weighted census not conserved");
  o.readS = std::chrono::duration<double>(t1 - t0).count();
  o.buildS = std::chrono::duration<double>(clk::now() - t1).count();
  return o;
}

void WriteAll(const std::filesystem::path& outdir, const std::string& id, const One& o) {
  const auto base = (outdir / id).string();
  { std::ofstream f(base + ".primaries.csv"); PrimaryRecords::Write(f, o.out); Require(bool(f), "write failed"); }
  { std::ofstream f(base + ".moments.csv"); BirthMoments::Write(f, o.out.moments); Require(bool(f), "write failed"); }
  {
    std::ofstream f(base + ".frame.json");
    f << std::setprecision(17) << "{\"patch_shift_cm\": " << o.frame.patch_shift_cm << ", \"u_in_mm\": " << o.frame.u_in_mm
      << ", \"w_in_mm\": " << o.frame.w_in_mm << ", \"base_U\": " << o.out.moments.base_U << ", \"base_V\": " << o.out.moments.base_V
      << ", \"stereo_tan\": 0.1, \"strip_pitch_mm\": 1.7}\n";
    Require(bool(f), "write failed");
  }
  {
    const auto& m = o.meta;
    std::ofstream f(base + ".event.json");
    f << std::setprecision(17) << "{\"crossing_id\": " << JsonStr(m.crossing_id) << ", \"source_channel\": " << JsonStr(m.channel)
      << ", \"storage_mode\": " << JsonStr(m.mode) << ", \"station\": " << m.station << ", \"det_id\": " << m.det
      << ", \"pdg\": " << m.pdg << ", \"reservoir_per_primary\": " << m.K << ", \"theta_u_deg\": " << Num(m.theta_u_deg)
      << ", \"theta_w_deg\": " << Num(m.theta_w_deg) << ", \"momentum_GeV\": " << Num(m.momentum_GeV) << ", \"path_length_mm\": " << Num(m.path_length_mm)
      << ", \"u_in_mm\": " << Num(o.frame.u_in_mm) << ", \"v_in_mm\": " << Num(m.v_in_mm) << ", \"w_in_mm\": " << Num(o.frame.w_in_mm)
      << ", \"u_out_mm\": " << Num(m.u_out_mm) << ", \"v_out_mm\": " << Num(m.v_out_mm) << ", \"w_out_mm\": " << Num(m.w_out_mm)
      << ", \"patch_shift_cm\": " << Num(o.frame.patch_shift_cm)
      << ", \"n_primaries\": " << m.n_primaries << ", \"n_primaries_zero_ions\": " << m.n_zero << ", \"ion_births_exact\": " << m.n_true
      << ", \"ion_rows_saved\": " << m.n_saved << ", \"clouds\": " << o.out.moments.clouds.size()
      << ", \"tool\": " << JsonStr(PrimaryRecords::kVersion) << "}\n";
    Require(bool(f), "write failed");
  }
}
}  // namespace

int main(int argc, char** argv) {
  const auto tProcess = std::chrono::steady_clock::now();
  try {
    std::string list, outdir, sealed;
    bool keepGoing = false;
    for (int i = 1; i < argc; ++i) {
      const std::string x = argv[i];
      if (x == "--batch" && i + 2 < argc) { list = argv[++i]; outdir = argv[++i]; }
      else if (x == "--sealed" && i + 1 < argc) sealed = argv[++i];
      else if (x == "--keep-going") keepGoing = true;
      else throw std::runtime_error("unknown argument " + x);
    }
    Require(!list.empty() && !outdir.empty() && !sealed.empty(),
            "usage: primary_lut_extract --batch LIST.txt OUTDIR --sealed sealed_validation20.csv [--keep-going]");
    const auto sealedSlots = SealedSlots(sealed);
    std::vector<std::pair<std::string, std::string>> items;
    {
      std::ifstream L(list); Require(bool(L), "cannot read " + list);
      std::string id, path; std::set<std::string> seen;
      while (L >> id >> path) {
        Require(seen.insert(id).second, "duplicate event id " + id);
        Require(sealedSlots.count(SlotOf(id)) == 0, "REFUSED: " + id + " is a sealed validation slot; fix the list (nothing was opened)");
        items.emplace_back(id, path);
      }
    }
    Require(!items.empty(), "empty list");
    Require(!std::filesystem::exists(outdir), "output directory exists");
    std::filesystem::create_directories(outdir);
    std::ofstream j(std::filesystem::path(outdir) / "batch.json");
    j << std::setprecision(10) << "{\"tool\": " << JsonStr(PrimaryRecords::kVersion) << ", \"list\": " << JsonStr(list)
      << ", \"sealed_list\": " << JsonStr(sealed) << ", \"sealed_slots_refused\": " << sealedSlots.size() << ", \"events\": [\n";
    int n = 0, nFail = 0; long long nPrim = 0, nRows = 0;
    for (const auto& [id, path] : items) {
      One o;
      try {
        o = ProcessOne(path);
      } catch (const std::exception& e) {
        if (!keepGoing) throw;
        std::ofstream(std::filesystem::path(outdir) / (id + ".error.txt")) << e.what() << "\n";
        j << (n ? ",\n" : "") << "  {\"id\": " << JsonStr(id) << ", \"status\": \"FAILED\", \"error\": " << JsonStr(e.what()) << "}";
        std::cout << id << ": FAILED " << e.what() << "\n";
        ++n; ++nFail; continue;
      }
      WriteAll(outdir, id, o);
      nPrim += o.meta.n_primaries; nRows += (long long)o.out.rows.size();
      j << (n ? ",\n" : "") << "  {\"id\": " << JsonStr(id) << ", \"archive\": " << JsonStr(path) << ", \"status\": \"OK\""
        << ", \"primaries\": " << o.meta.n_primaries << ", \"zero_ion_primaries\": " << o.meta.n_zero
        << ", \"clouds\": " << o.out.moments.clouds.size() << ", \"read_validate_s\": " << o.readS << ", \"build_s\": " << o.buildS << "}";
      std::cout << id << ": primaries=" << o.meta.n_primaries << " clouds=" << o.out.moments.clouds.size() << "\n";
      ++n;
    }
    const double wall = std::chrono::duration<double>(std::chrono::steady_clock::now() - tProcess).count();
    j << "\n], \"n_events\": " << n << ", \"n_failed\": " << nFail << ", \"primaries\": " << nPrim << ", \"rows\": " << nRows
      << ", \"process_wall_s\": " << wall << "}\n";
    if (nFail) { std::cout << "BATCH FAILURES " << nFail << " of " << n << "\n"; return 3; }
    std::cout << "PASS primary_lut_extract events=" << n << " primaries=" << nPrim << " wall " << wall << " s\n";
    return 0;
  } catch (const std::exception& e) { std::cerr << e.what() << "\n"; return 2; }
}

// Full-waveform central33 v2 bounded K2A replay of EXISTING cloud-moment files.
// No Geant4, Heed, Garfield++ or LUT sampling: the moments are read as they are.
//
// Same evaluator (K2AStripEvaluatorCentral33Bounded.hh), same anode-accumulation backend (kernel_eval_anode_accum.cc)
// and same omission bounds as k2a_batch_central33_100ns (0.001 fC absolute, 1e-6 relative, R_EFF_ABOVE_GRID only),
// but the whole 0-7000 ns window at 10 ns instead of one 100 ns endpoint.
//
//   k2a_waveforms_central33 --kernel DIR --kernel-id SHA --manifest jobs.csv --out FRESH_DIR
//
// Outputs (FRESH_DIR is refused if it exists):
//   events.csv          one row per manifest job, in manifest order. class STRICT (no omission), BOUNDED (accepted after
//                       the bounded omission) or BLOCKED; status names; birth / blocked / omitted charge; the PHYSICAL
//                       strip labels of each plane (space separated, ascending); ion and approximate prompt-electron
//                       charge summed over the plane's strips and integrated from 0 to t (double precision, exact sums
//                       of the evaluator's bins: t = 25 ... 7000 ns uses floor(t / 10 ns) bins); evaluation time.
//   clouds_flagged.csv  every cloud carrying a blocking status, with its moments and whether it was omitted.
//   waveforms.f32       accepted events only, little-endian, at byte offset wf_offset of events.csv:
//                         float32 ion current [fC/ns]: U strips x bins (strip-major, strips as in U_strips), then V;
//                         then the approximate prompt-electron current, which is non-zero only in the bin of each
//                         cloud's T1 time, as sparse triples (int32 strip row, int32 bin, float32 fC/ns): neU for U,
//                         then neV for V.
//   run.json            configuration, kernel identity, counts per class, timing, bytes written, layout.
#include "K2AStripEvaluatorCentral33Bounded.hh"

#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace {
const char* kDriver = "k2a_waveforms_central33 v1";
const int kTimes[] = {25, 50, 100, 200, 500, 1000, 2000, 5000, 7000};

struct Job { std::string id, file, edep, primaries, source, station; };

std::string Next(int& i, int argc, char** argv, const std::string& key) {
  if (++i >= argc) throw std::runtime_error("missing value for " + key);
  return argv[i];
}
std::vector<std::string> Split(const std::string& s) {
  std::vector<std::string> f;
  std::size_t start = 0;
  while (true) {
    const auto end = s.find(',', start);
    f.push_back(s.substr(start, end == std::string::npos ? std::string::npos : end - start));
    if (end == std::string::npos) break;
    start = end + 1;
  }
  return f;
}
std::vector<Job> LoadJobs(const std::string& path) {
  std::ifstream in(path);
  if (!in) throw std::runtime_error("cannot read manifest " + path);
  std::string s;
  if (!std::getline(in, s)) throw std::runtime_error("empty manifest " + path);
  if (!s.empty() && s.back() == '\r') s.pop_back();
  if (s != "id,moments_path,edep_eV,n_primaries,source,station")
    throw std::runtime_error("manifest header mismatch: " + s);
  std::vector<Job> jobs;
  while (std::getline(in, s)) {
    if (!s.empty() && s.back() == '\r') s.pop_back();
    if (s.empty()) continue;
    const auto f = Split(s);
    if (f.size() != 6) throw std::runtime_error("invalid manifest row: " + s);
    jobs.push_back({f[0], f[1], f[2], f[3], f[4], f[5]});
  }
  if (jobs.empty()) throw std::runtime_error("no jobs in " + path);
  std::set<std::string> ids;
  for (const auto& j : jobs) if (!ids.insert(j.id).second) throw std::runtime_error("duplicate job id " + j.id);
  return jobs;
}
std::string Clean(const std::string& s) {
  if (s.find_first_of(",\n\r\"") != std::string::npos) throw std::runtime_error("unexpected separator in field: " + s);
  return s;
}
std::string Esc(const std::string& s) {   // JSON string escaping for paths and ids
  std::string o;
  for (char c : s) {
    if (c == '"' || c == '\\') { o += '\\'; o += c; }
    else if (static_cast<unsigned char>(c) < 0x20) { char b[8]; std::snprintf(b, sizeof b, "\\u%04x", c); o += b; }
    else o += c;
  }
  return o;
}
// charge on one plane, summed over strips, integrated over the first `bins` bins
double Integral(const std::vector<double>& wf, std::size_t nstrips, int nb, int bins, double dt) {
  double q = 0.;
  for (std::size_t s = 0; s < nstrips; ++s)
    for (int b = 0; b < bins; ++b) q += wf[s * nb + b] * dt;
  return q;
}
}  // namespace

int main(int argc, char** argv) {
  try {
    std::string kernel, manifest, out, expected;
    for (int i = 1; i < argc; ++i) {
      const std::string k = argv[i];
      if (k == "--kernel") kernel = Next(i, argc, argv, k);
      else if (k == "--manifest") manifest = Next(i, argc, argv, k);
      else if (k == "--out") out = Next(i, argc, argv, k);
      else if (k == "--kernel-id") expected = Next(i, argc, argv, k);
      else throw std::runtime_error("unknown option " + k);
    }
    if (kernel.empty() || manifest.empty() || out.empty() || expected.empty())
      throw std::runtime_error("usage: k2a_waveforms_central33 --kernel DIR --kernel-id SHA --manifest jobs.csv --out FRESH_DIR");
    if (std::filesystem::exists(out)) throw std::runtime_error("output exists (refusing overwrite): " + out);
    const auto jobs = LoadJobs(manifest);
    const auto t_start = std::chrono::steady_clock::now();
    const auto k = K2AStrip::KernelTable::Open(kernel, expected, true, false);   // identity checked against --kernel-id
    K2AStrip::Config cfg;
    cfg.model = "K2A"; cfg.half_strips = 5; cfg.window_ns = 7000.; cfg.dt_ns = 10.;
    cfg.omit_abs_fC = .001; cfg.omit_rel = 1e-6;
    K2AStrip::Evaluator evaluate(*k, cfg);
    std::filesystem::create_directories(out);
    std::ofstream ev(out + "/events.csv"), cl(out + "/clouds_flagged.csv");
    std::ofstream wf(out + "/waveforms.f32", std::ios::binary);
    if (!ev || !cl || !wf) throw std::runtime_error("cannot create outputs in " + out);
    ev << std::setprecision(17);
    cl << std::setprecision(17);
    ev << "id,source,station,edep_eV,n_primaries,class,k2a_usable,strict_usable,k2a_status,n_clouds,charge_fC,"
          "blocked_charge_fC,omitted_fC,omitted_clouds,omitted_fraction,nbins,dt_ns,U_strips,V_strips,wf_offset,nU,nV,"
          "neU,neV,evaluate_ms,U_ion_total_fC,U_electron_total_fC,V_ion_total_fC,V_electron_total_fC,U_peak_current_fC_ns,"
          "V_peak_current_fC_ns";
    for (int t : kTimes) ev << ",U_ion_fC_t" << t << ",U_electron_fC_t" << t << ",V_ion_fC_t" << t << ",V_electron_fC_t" << t;
    ev << "\n";
    cl << "id,primary,wire,r_eff_um,N_fC,t_ns,D_U_mm,D_V_mm,status,omitted\n";
    std::map<std::string, int> n_class, n_status;
    double eval_s = 0., charge_omitted = 0.;
    std::uint64_t offset = 0;
    std::size_t done = 0;
    for (const auto& j : jobs) {
      const auto event = K2AStrip::ReadMomentsCsv(j.file);
      const auto r = evaluate.Evaluate(event);
      eval_s += r.evaluate_s;
      const bool strict = r.usable && r.omitted_clouds == 0;
      const std::string klass = !r.usable ? "BLOCKED" : (strict ? "STRICT" : "BOUNDED");
      ++n_class[klass];
      ++n_status[K2AStrip::StatusNames(r.status & K2AStrip::kBlocking)];
      for (const auto& c : r.clouds)
        if (c.status & K2AStrip::kBlocking)
          cl << Clean(j.id) << ',' << c.primary << ',' << c.wire << ',' << c.r_eff_um << ',' << c.N_fC << ',' << c.t_ns << ','
             << c.D_U_mm << ',' << c.D_V_mm << ',' << K2AStrip::StatusNames(c.status) << ','
             << ((r.usable && (c.status & K2AStrip::R_EFF_ABOVE_GRID)) ? "true" : "false") << '\n';
      ev << Clean(j.id) << ',' << Clean(j.source) << ',' << Clean(j.station) << ',' << Clean(j.edep) << ','
         << Clean(j.primaries) << ',' << klass << ',' << (r.usable ? "true" : "false") << ',' << (strict ? "true" : "false")
         << ',' << K2AStrip::StatusNames(r.status) << ',' << r.clouds.size() << ',' << r.charge_fC << ','
         << r.blocked_charge_fC << ',' << r.omitted_fC << ',' << r.omitted_clouds << ','
         << (r.charge_fC > 0 ? r.omitted_fC / r.charge_fC : 0.) << ',' << r.nbins << ',' << r.dt_ns << ',';
      if (!r.usable) {
        ev << ",,,,,,," << r.evaluate_s * 1e3 << ",,,,,,";
        for (std::size_t q = 0; q < sizeof kTimes / sizeof *kTimes; ++q) ev << ",,,,";
        ev << '\n';
      } else {
        if (r.nbins != 700 || r.dt_ns != 10.) throw std::runtime_error("unexpected time grid for " + j.id);
        charge_omitted += r.omitted_fC;
        const K2AStrip::Plane* pl[2] = {&r.U, &r.V};
        std::uint64_t ne[2] = {0, 0};
        for (int p = 0; p < 2; ++p) {
          const auto& x = *pl[p];
          if (x.ion.size() != x.strips.size() * std::size_t(r.nbins) || x.electron.size() != x.ion.size())
            throw std::runtime_error("plane dimensions inconsistent for " + j.id);
          for (std::size_t s = 0; s < x.strips.size(); ++s) ev << (s ? " " : "") << x.strips[s];
          ev << ',';
          for (double v : x.ion) if (!std::isfinite(v)) throw std::runtime_error("non-finite ion current in " + j.id);
          for (double v : x.electron) {
            if (!std::isfinite(v)) throw std::runtime_error("non-finite electron current in " + j.id);
            if (v != 0.) ++ne[p];
          }
        }
        ev << offset << ',' << r.U.strips.size() << ',' << r.V.strips.size() << ',' << ne[0] << ',' << ne[1] << ','
           << r.evaluate_s * 1e3;
        for (int p = 0; p < 2; ++p) {
          const auto& x = *pl[p];
          ev << ',' << Integral(x.ion, x.strips.size(), r.nbins, r.nbins, r.dt_ns) << ','
             << Integral(x.electron, x.strips.size(), r.nbins, r.nbins, r.dt_ns);
        }
        for (int p = 0; p < 2; ++p) {
          const auto& x = *pl[p];
          double peak = 0.;
          for (int b = 0; b < r.nbins; ++b) {
            double s = 0.;
            for (std::size_t q = 0; q < x.strips.size(); ++q) s += x.ion[q * r.nbins + b] + x.electron[q * r.nbins + b];
            peak = std::max(peak, s);
          }
          ev << ',' << peak;
        }
        for (int t : kTimes) {
          const int bins = int(std::floor(t / r.dt_ns + 1e-9));
          for (int p = 0; p < 2; ++p) {
            const auto& x = *pl[p];
            ev << ',' << Integral(x.ion, x.strips.size(), r.nbins, bins, r.dt_ns) << ','
               << Integral(x.electron, x.strips.size(), r.nbins, bins, r.dt_ns);
          }
        }
        ev << '\n';
        for (int p = 0; p < 2; ++p) {
          std::vector<float> f(pl[p]->ion.begin(), pl[p]->ion.end());
          wf.write(reinterpret_cast<const char*>(f.data()), std::streamsize(f.size() * sizeof(float)));
          offset += f.size() * sizeof(float);
        }
        for (int p = 0; p < 2; ++p) {
          const auto& x = *pl[p];
          for (std::size_t s = 0; s < x.strips.size(); ++s)
            for (int b = 0; b < r.nbins; ++b) {
              const double v = x.electron[s * r.nbins + b];
              if (v == 0.) continue;
              const std::int32_t sr = std::int32_t(s), bi = b;
              const float fv = float(v);
              wf.write(reinterpret_cast<const char*>(&sr), 4);
              wf.write(reinterpret_cast<const char*>(&bi), 4);
              wf.write(reinterpret_cast<const char*>(&fv), 4);
              offset += 12;
            }
        }
      }
      if (++done % 50 == 0) {
        ev.flush(); wf.flush();
        std::cerr << "completed " << done << "/" << jobs.size() << " strict=" << n_class["STRICT"]
                  << " bounded=" << n_class["BOUNDED"] << " blocked=" << n_class["BLOCKED"] << '\n';
      }
    }
    ev.close(); cl.close(); wf.close();
    if (!ev || !cl || !wf) throw std::runtime_error("failed writing outputs");
    const double proc_s = std::chrono::duration<double>(std::chrono::steady_clock::now() - t_start).count();
    std::ofstream js(out + "/run.json");
    js << std::setprecision(17) << "{\n"
       << "  \"driver\": \"" << kDriver << "\",\n  \"evaluator\": \"" << K2AStrip::kVersion
       << " (K2AStripEvaluatorCentral33Bounded.hh + kernel_eval_anode_accum.cc)\",\n"
       << "  \"kernel_dir\": \"" << Esc(kernel) << "\",\n  \"kernel_id\": \"" << k->kernel_id << "\",\n"
       << "  \"manifest\": \"" << Esc(manifest) << "\",\n  \"manifest_sha256\": \"" << K2AKernelIO::Sha256::OfFile(manifest)
       << "\",\n  \"config\": {\"model\": \"K2A\", \"half_strips\": 5, \"window_ns\": 7000, \"dt_ns\": 10, "
       << "\"omit_abs_fC\": 0.001, \"omit_rel\": 1e-06, \"omission_eligible\": \"R_EFF_ABOVE_GRID only\"},\n"
       << "  \"jobs\": " << jobs.size() << ",\n  \"class_counts\": {\"STRICT\": " << n_class["STRICT"]
       << ", \"BOUNDED\": " << n_class["BOUNDED"] << ", \"BLOCKED\": " << n_class["BLOCKED"] << "},\n"
       << "  \"blocking_status_counts\": {";
    bool first = true;
    for (const auto& [s, n] : n_status) { js << (first ? "" : ", ") << "\"" << s << "\": " << n; first = false; }
    js << "},\n  \"omitted_charge_total_fC\": " << charge_omitted << ",\n"
       << "  \"timing_s\": {\"kernel_verify\": " << k->verify_s << ", \"kernel_load\": " << k->load_s
       << ", \"evaluate_sum\": " << eval_s << ", \"process_total\": " << proc_s << "},\n"
       << "  \"bytes\": {\"waveforms_f32\": " << std::filesystem::file_size(out + "/waveforms.f32")
       << ", \"events_csv\": " << std::filesystem::file_size(out + "/events.csv")
       << ", \"clouds_flagged_csv\": " << std::filesystem::file_size(out + "/clouds_flagged.csv") << "},\n"
       << "  \"integration_times_ns\": [25, 50, 100, 200, 500, 1000, 2000, 5000, 7000],\n"
       << "  \"layout\": \"per accepted event at wf_offset: float32 ion [nU*nbins] then [nV*nbins] (strip-major, fC/ns); "
          "then int32,int32,float32 (strip row, bin, fC/ns) prompt-electron triples: neU for U then neV for V; "
          "little-endian\",\n"
       << "  \"complete\": true\n}\n";
    if (!js) throw std::runtime_error("failed writing run.json");
    std::cout << "PASS central33 waveforms: " << jobs.size() << " jobs; strict=" << n_class["STRICT"] << " bounded="
              << n_class["BOUNDED"] << " blocked=" << n_class["BLOCKED"] << " omitted_total_fC=" << charge_omitted
              << " kernel_id=" << k->kernel_id << " evaluate_s=" << eval_s << " process_s=" << proc_s << '\n';
    return 0;
  } catch (const std::exception& e) {
    std::cerr << "K2A WAVEFORM ERROR: " << e.what() << '\n';
    return 2;
  }
}

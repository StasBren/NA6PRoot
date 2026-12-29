"""Figures of the threshold scan from the CSV tables. usage: fig_scan.py TABLE_DIR OUT_DIR"""
import csv, sys, numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
T, O = sys.argv[1:3]; R = {}
for f in ('a_base', 'b_base', 'b_u20_b_b35'):
    for r in csv.DictReader(open(f'{T}/threshold_scan_{f}.csv')): R.setdefault((r['sample'], r['window_ns']), []).append(r)
def g(s, w, k, d=None, none=False):
    q = [r for r in R[(s, w)] if (r['threshold_pct'] != 'none') or none]; v = lambda c: np.array([float(r[c]) if r[c] not in ('', 'none') else np.nan for r in q]); return v('threshold_pct'), v(k) / (v(d) if d else 1.)
B, C, A, G = '#257de0', '#f47230', '#00b894', '#666666'; plt.rcParams.update({'font.size': 12, 'axes.spines.top': False, 'axes.spines.right': False, 'axes.edgecolor': '#999999', 'axes.titlesize': 12.5, 'axes.titlelocation': 'left', 'legend.frameon': False, 'legend.fontsize': 10.5, 'lines.linewidth': 2})
s, w = 'b_base', '200'; n = int(R[(s, w)][0]['n_crossings']); X = 'порог, % от анодного заряда события'
f, a = plt.subplots(2, 3, figsize=(17, 9.6), constrained_layout=True); a = a.ravel()
for k, c, m in (('U', B, 'o'), ('V', C, 'x')):
    x, y = g(s, w, k + '_size_hit'); a[0].plot(x, y, color=c, marker=m, ms=5, ls='-' if k == 'U' else '--', label=f'{k}, если кластер найден')
    x, y = g(s, w, k + '_size_all'); a[0].plot(x, y, color=c, lw=1, ls=':', label=f'{k}, все пересечения (нет кластера = 0)')
a[0].set(title='Сколько стрипов в главном кластере', xlabel=X, ylabel='среднее число стрипов', xlim=(0, 6), ylim=(0, 10)); a[0].legend()
x = g(s, w, 'U_P0')[0]; P = np.array([g(s, w, f'U_P{i}')[1] for i in ('0', '1', '2', '3', '4', '5plus')]); sh = ['#e4e4e4', '#cfe2f8', '#9cc4f1', '#66a3e8', '#257de0', '#12457f']
a[1].stackplot(x, P, colors=sh, edgecolor='white', linewidth=1.2); a[1].set(title='Доля событий по размеру кластера (U)', xlabel=X, ylabel='доля пересечений', xlim=(0, 6), ylim=(0, 1))
for i, (px, py, t) in enumerate(((5.35, .5, 'нет\nкластера'), (4.12, .45, '1'), (3.3, .4, '2'), (2.05, .45, '3'), (1.15, .3, '4'), (.35, .5, '≥5'))): a[1].text(px, py, t, color='white' if i > 2 else '#191919', ha='center', fontsize=12)
for d, l, c, st, m in (('n_U', 'U', B, '-', 'o'), ('n_V', 'V', C, '--', 'x'), ('n_both', 'U и V вместе', '#191919', '-', None), ('n_any', 'хотя бы одна', A, '-', None)): x, y = g(s, w, d, 'n_crossings'); a[2].plot(x, 100 * y, color=c, ls=st, marker=m, ms=5, label=l)
a[2].set(title='Эффективность', xlabel=X, ylabel='% пересечений', xlim=(2, 6), ylim=(0, 105)); a[2].legend()
for y0, t in ((99, '99%'), (95, '95%')): a[2].axhline(y0, color='#bbbbbb', lw=.8)
for k, c, st in (('U', B, '-'), ('V', C, '--')):
    x, y = g(s, w, k + '_cluster_over_QA_pct'); a[3].plot(x, y, color=c, ls=st, marker='o' if k == 'U' else 'x', ms=5, label=f'главный кластер, {k}'); x, y = g(s, w, k + '_lead_over_QA_pct'); a[3].plot(x, y, color=c, ls=st, lw=1.2, label=f'ведущий стрип, {k}')
a[3].set(title='Какой заряд остаётся в кластере', xlabel=X, ylabel='% анодного заряда', xlim=(0, 6), ylim=(0, 17)); a[3].legend()
for k, c, st in (('U', B, '-'), ('V', C, '--')): x, y = g(s, w, k + '_kept_of_plane_mean_pct'); a[4].plot(x, y, color=c, ls=st, marker='o' if k == 'U' else 'x', ms=5, label=k)
a[4].set(title='Доля заряда плоскости внутри кластера', xlabel=X, ylabel='% (события с кластером)', xlim=(0, 6), ylim=(0, 105)); a[4].legend()
x, y = g(s, w, 'n_both', 'n_crossings'); a[5].plot(x, 100 * y, color='#191919', label='порог от заряда этого же события'); x, y = g(s, '200fixed', 'n_both', 'n_crossings'); a[5].plot(x, 100 * y, color=C, marker='o', ms=5, label='одинаковый порог в фКл для всех событий\n(% от медианного анодного заряда 210 фКл)')
a[5].set(title='U и V вместе: относительный и постоянный порог', xlabel='порог, %', ylabel='% пересечений', xlim=(0, 12), ylim=(0, 140), yticks=range(0, 101, 20)); a[5].legend(loc='upper right')
f.suptitle(f'Симуляция: {n:,} пересечений мюонов, камера 3+3 мм, 2100 В, Ar/CO₂ 70:30, стрипы 1.7 мм, заряд за 200 нс, без шума и электроники'.replace(',', ' ', 1), fontsize=13, x=.01, ha='left'); f.savefig(O + '/threshold_scan_main.png', dpi=130)
f, a = plt.subplots(2, 3, figsize=(17, 9.6), constrained_layout=True); a = a.ravel(); sq = ['#9cc4f1', '#66a3e8', '#257de0', '#12457f']
for t, c in zip(('50', '100', '200', '500'), sq): x, y = g(s, t, 'U_size_hit'); a[0].plot(x, y, color=c, label=f'{t} нс'); x, y = g(s, t, 'n_both', 'n_crossings'); a[1].plot(x, 100 * y, color=c, label=f'{t} нс')
x, y = g(s, 'vmm200', 'U_size_hit'); a[0].plot(x, y, color=C, ls='--', label='пик VMM3a, 200 нс'); x, y = g(s, 'vmm200', 'n_both', 'n_crossings'); a[1].plot(x, 100 * y, color=C, ls='--', label='пик VMM3a, 200 нс')
a[0].set(title='Размер кластера и время интегрирования (U)', xlabel=X, ylabel='среднее число стрипов', xlim=(0, 6), ylim=(0, 10)); a[1].set(title='Эффективность U и V вместе', xlabel=X, ylabel='% пересечений', xlim=(0, 6), ylim=(0, 105)); a[0].legend(); a[1].legend(loc='lower left')
for q, c in zip(('0.5', '1', '2', '3', '4'), ['#cfe2f8'] + sq): r = next(r for r in R[(s, w)] if r['threshold_pct'] == q); a[2].plot(range(6), [float(r[f'U_P{i}']) for i in ('0', '1', '2', '3', '4', '5plus')], color=c, marker='o', label=f'порог {q}%')
a[2].set(title='Распределение размеров (U)', xlabel='стрипов в главном кластере', ylabel='доля пересечений', ylim=(0, 1.05), xticks=range(6)); a[2].set_xticklabels(['0', '1', '2', '3', '4', '≥5']); a[2].legend()
for k, l, i in (('u', 'поперёк проволок (u)', 3), ('w', 'вдоль проволок (w)', 4)):
    x, y = g(s, w, f'sd_{k}_um'); ok = x <= 4.5; a[i].plot(x[ok], y[ok] / 1e3, color=B, marker='o', ms=5, label='SD, выжившие события'); x, y = g(s, w, f's68_{k}_um'); a[i].plot(x[ok], y[ok] / 1e3, color=C, marker='o', ms=5, label='σ68'); x, y = g(s, w, f'sd_{k}_common_um'); a[i].plot(x, y / 1e3, color='#191919', lw=0, marker='s', ms=8, mfc='none', label='SD, одни и те же события'); a[i].set(title='Ошибка координаты ' + l, xlabel=X, ylabel='мм', xlim=(0, 4.6), ylim=(0, .42 if k == 'w' else 3.6)); a[i].legend(loc='upper left')
for k, c, l in (('b_base', '#191919', 'исходная модель'), ('b_u20', C, '20% ионов равномерно'), ('b_b35', A, 'лавина SD 35°')): x, y = g(k, w, 'U_size_all'); a[5].plot(x, y, color=c, ls='-' if k == 'b_base' else '--', lw=2 if k == 'b_base' else 1.6, label=l)
a[5].set(title='Меняет ли размер ширина лавины? (U)', xlabel=X, ylabel='среднее число стрипов, все события', xlim=(0, 6), ylim=(0, 10)); a[5].legend()
f.suptitle('Симуляция, та же выборка: зависимость от времени, координаты и формы лавины', fontsize=13, x=.01, ha='left'); f.savefig(O + '/threshold_scan_details.png', dpi=130)

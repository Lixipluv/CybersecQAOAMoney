"""Figuras e métricas derivadas do relatório técnico.

Usa apenas resultados já salvos (resultados/, resultados_reducao/) e o modelo
de projeto.py. Nenhum parâmetro é reotimizado: as probabilidades exatas são
recalculadas com os ângulos finais registrados em cada resultado.json.

Uso (a partir da raiz do repositório):
    python relatorio/gerar_figuras.py
"""
import csv
import json
import math
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

RAIZ = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(RAIZ))
from projeto import tabela, estado, circuito, valores  # noqa: E402

FIG = Path(__file__).with_name('figuras')
FIG.mkdir(exist_ok=True)

# Paleta categórica de referência (ordem fixa) e tintas de texto.
AZUL, LARANJA, AQUA = '#257de0', '#f47230', '#00b894'
TEXTO, TEXTO2, GRADE = '#191919', '#666666', '#e3e3e3'
plt.rcParams.update({
    'font.size': 9, 'axes.edgecolor': TEXTO2, 'axes.labelcolor': TEXTO,
    'xtick.color': TEXTO2, 'ytick.color': TEXTO2, 'axes.grid': True,
    'grid.color': GRADE, 'grid.linewidth': 0.6, 'axes.axisbelow': True,
    'axes.spines.top': False, 'axes.spines.right': False,
    'axes.titlesize': 9.5, 'axes.titleweight': 'bold', 'legend.frameon': False,
    'savefig.dpi': 200, 'savefig.bbox': 'tight',
    'font.family': 'DejaVu Sans', 'pdf.fonttype': 42,
})

D = json.loads((RAIZ / 'instancia.json').read_text())
EXP = json.loads((RAIZ / 'resultados' / 'experimentos.json').read_text())


def instancia(k):
    inst = dict(D)
    inst['controles'] = D['controles'][:k]
    inst['orcamento'] = max(1, int(sum(c['custo'] for c in inst['controles']) * D['fracao_orcamento']))
    return inst


def pasta(r):
    amb = 'ruido' if r['ambiente'] != 'ideal' else 'ideal'
    return RAIZ / 'resultados' / f"n{r['controles']}_p{r['p']}_rep{r['seed'] - 42}_{amb}"


def ler_medicoes(r):
    with (pasta(r) / 'medicoes.csv').open() as f:
        return [dict(b=row['bitstring'], s=int(row['shots'])) for row in csv.DictReader(f)]


# ---------------------------------------------------------------- métricas
metricas = {'instancias': {}, 'execucoes': []}
cache = {}
for k in range(3, 8):
    inst = instancia(k)
    R, a, rho, Q, h, J, C, bits, costs, V, E = tabela(inst)
    n, B = len(a), inst['orcamento']
    feas = costs <= B
    vbest = V[feas].max()
    opt = feas & np.isclose(V, vbest, atol=1e-10, rtol=0)
    gs = np.isclose(E, E.min(), atol=1e-9, rtol=0)
    qubo_feas = np.isclose(bits @ a, B)  # folga consistente: igualdade exata
    # Verificação estado a estado: QUBO matricial e Ising reproduzem a mesma energia.
    z = 1 - 2 * bits
    assert np.allclose(np.einsum('bi,ij,bj->b', bits, Q, bits) + rho * B * B, E, atol=1e-8)
    assert np.allclose(z @ h + np.einsum('bi,ij,bj->b', z, J, z) + C, E, atol=1e-8)
    port = np.unique(bits[:, :k], axis=0)
    nfeas_port = int((port @ a[:k] <= B).sum())
    cache[k] = dict(inst=inst, R=R, a=a, rho=rho, h=h, J=J, C=C, bits=bits, costs=costs, V=V, E=E,
                    feas=feas, opt=opt, gs=gs, qf=qubo_feas, n=n)
    metricas['instancias'][k] = {
        'controles': k, 'orcamento': B, 'folga': n - k, 'qubits': n, 'rho': rho,
        'escala': float(np.abs(E).max()), 'termos_lineares': int(np.count_nonzero(np.abs(h) > 1e-12)),
        'interacoes_ZZ': int(np.count_nonzero(np.abs(J) > 1e-12)),
        'densidade_ZZ': float(np.count_nonzero(np.abs(J) > 1e-12) / (n * (n - 1) / 2)),
        'portfolios': 2 ** k, 'portfolios_factiveis': nfeas_port,
        'estados_otimos_decisao': int(opt.sum()), 'estados_fundamentais_QUBO': int(gs.sum()),
        'Popt_uniforme': float(opt.mean()), 'Pfeas_uniforme': float(feas.mean()),
        'PGS_uniforme': float(gs.mean()), 'PQUBO_uniforme': float(qubo_feas.mean()),
        'valor_otimo': float(vbest), 'E_otima': float(E.min()),
        'controles_otimos': [D['controles'][i]['nome'] for i in range(k) if bits[np.argmax(gs), i]],
        'custo_otimo': float(costs[np.argmax(gs)]),
        'h_min': float(h.min()), 'h_max': float(h.max()),
        'J_min': float(J[np.abs(J) > 1e-12].min()), 'J_max': float(J.max()),
    }

for r in EXP:
    c = cache[r['controles']]
    ch = min(r['otimizacoes'], key=lambda o: o['energia_final'])
    prob = np.abs(estado(np.array(ch['finais']), c['E'], c['n'])) ** 2
    med = ler_medicoes(r)
    idx = np.array([int(m['b'], 2) for m in med])
    cnt = np.array([m['s'] for m in med])
    shots = cnt.sum()
    modo_exato = int(np.argmax(prob))
    # Portfólio decodificado mais frequente (somando todas as folgas).
    k = r['controles']
    port = defaultdict(int)
    for i, s in zip(idx, cnt):
        port[tuple(c['bits'][i, :k].astype(int))] += s
    port_modo = max(port, key=port.get)
    metricas['execucoes'].append({
        'controles': k, 'p': r['p'], 'ambiente': r['ambiente'], 'seed': r['seed'],
        'Popt': r['Popt'], 'Pfeas': r['Pfeas'], 'Paceitavel': r['Paceitavel'],
        'Popt_exata': float(prob[c['opt']].sum()), 'Pfeas_exata': float(prob[c['feas']].sum()),
        'PGS_exata': float(prob[c['gs']].sum()), 'PQUBO_exata': float(prob[c['qf']].sum()),
        'PGS_shots': float(cnt[c['gs'][idx]].sum() / shots), 'PQUBO_shots': float(cnt[c['qf'][idx]].sum() / shots),
        'estado_mais_provavel_e_fundamental': bool(c['gs'][modo_exato]),
        'energia_estado_mais_provavel': float(c['E'][modo_exato]),
        'portfolio_mais_frequente': [D['controles'][i]['nome'] for i in range(k) if port_modo[i]],
        'portfolio_mais_frequente_fracao': port[port_modo] / shots,
        'portfolio_otimo_fracao': float(r['Popt']),
        'iniciais': ch['iniciais'], 'finais': ch['finais'],
        'avaliacoes_total': sum(o['avaliacoes'] for o in r['otimizacoes']),
        'energia_inicial': ch['energia_inicial'], 'energia_final': ch['energia_final'],
        'energia_esperada_ideal': r['energia_esperada_ideal'], 'E_otima': r['E_otima'],
        'E_melhor_medido': r['E_melhor_medido'], 'melhor_medido': r['melhor_medido']['bitstring'],
        'mais_frequente': r['mais_frequente']['bitstring'],
        'convergiu': [o['convergiu'] for o in r['otimizacoes']],
        'otimizacao_s': r['otimizacao_s'], 'execucao_s': r['execucao_s'],
        'logico': r['logico'], 'transpilado': r['transpilado'],
        'termos_lineares': r['termos_lineares'], 'interacoes_ZZ': r['interacoes_ZZ'],
        'melhor_factivel_valor': r['melhor_factivel']['valor'], 'valor_otimo': r['valor_otimo'],
    })


def grupo(k, p=1, amb='ideal'):
    return [e for e in metricas['execucoes'] if e['controles'] == k and e['p'] == p and e['ambiente'] == amb]


def ms(lista, f):
    v = [f(e) for e in lista]
    return float(np.mean(v)), float(np.std(v))


# Instâncias maiores do estudo de redução (QAOA completo, outra penalidade).
maiores = []
for nome in ['prefixo_7', 'sintetico_8', 'custos_mdc5', 'todos_cabem', 'sintetico_10']:
    for s in (42, 43, 44):
        d = json.loads((RAIZ / 'resultados_reducao' / f'{nome}_seed{s}_qaoa_completo' / 'resultado.json').read_text())
        pi, fr = d['probabilidades_ideais'], d.get('frequencias_ruido')
        maiores.append({'instancia': nome, 'seed': s, 'controles': d['controles'], 'orcamento': d['orcamento'],
                        'qubits': d['qubits_modelo_original'], 'gates_2q': d['gates_2q_total_circuitos'],
                        'Popt_exata': pi['Popt'], 'Pfeas_exata': pi['Pfeas'], 'Popt_shots': pi['Popt_shots'],
                        'Pfeas_shots': pi['Pfeas_shots'], 'P95_exata': pi['P95'],
                        'Paceitavel': pi['Paceitavel'], 'otima_verificada': d['otima_verificada'],
                        'gap': d['gap_relativo'], 'tempo_s': d['tempo_total_metodo_s'],
                        'ruido': fr})
metricas['instancias_maiores'] = maiores

# ------------------------------------------------- avaliação no contexto ODS
c7 = cache[7]
R7, a7, B7 = c7['R'], c7['a'][:7], c7['inst']['orcamento']
q = np.array(D['relevancia_taticas'])
T = np.array([c['taticas'] for c in D['controles']])


def avaliar(sel):
    x = np.zeros(7)
    x[list(sel)] = 1
    cob = float((np.minimum(1, x @ T) @ q) / q.sum())
    taticas = [D['nomes_taticas'][j] for j in range(len(q)) if (x @ T)[j] > 0]
    return {'controles': [D['controles'][i]['nome'] for i in sel], 'custo': float(x @ a7),
            'valor': float(x @ R7), 'cobertura': cob, 'taticas_cobertas': len(taticas),
            'aceitavel': bool(x @ a7 <= B7 and x @ R7 >= D['valor_minimo'] and cob >= D['cobertura_minima'])}


def guloso(chave):
    sel, usado = [], 0
    for i in sorted(range(7), key=chave):
        if usado + a7[i] <= B7:
            sel.append(i)
            usado += a7[i]
    return sel


todos = [tuple(i for i in range(7) if (m >> i) & 1) for m in range(128)]
factiveis = [s for s in todos if sum(a7[i] for i in s) <= B7]
aval_fact = [avaliar(s) for s in factiveis]
otimo = avaliar([0, 1, 6])
cenarios = {
    'Ordem numérica CIS (1, 2, 4, ...)': avaliar(guloso(lambda i: i)),
    'Maior valor individual primeiro': avaliar(guloso(lambda i: -R7[i])),
    'Guloso valor/custo': avaliar(guloso(lambda i: -R7[i] / a7[i])),
    'Portfólio factível aleatório (média)': {
        'controles': [], 'custo': float(np.mean([v['custo'] for v in aval_fact])),
        'valor': float(np.mean([v['valor'] for v in aval_fact])),
        'cobertura': float(np.mean([v['cobertura'] for v in aval_fact])),
        'taticas_cobertas': float(np.mean([v['taticas_cobertas'] for v in aval_fact])),
        'aceitavel': float(np.mean([v['aceitavel'] for v in aval_fact]))},
    'Otimizado (DP = melhor amostra QAOA)': otimo,
}
for nome, v in cenarios.items():
    v['delta_valor_%'] = 100 * (otimo['valor'] - v['valor']) / v['valor'] if v['valor'] else None
    v['delta_cobertura_pp'] = 100 * (otimo['cobertura'] - v['cobertura'])
metricas['ods'] = {'cenarios': cenarios, 'portfolios_factiveis': len(factiveis),
                   'portfolios_aceitaveis': int(sum(v['aceitavel'] for v in aval_fact)),
                   'rank_otimo_cobertura': int(sum(v['cobertura'] > otimo['cobertura'] + 1e-12 for v in aval_fact)) + 1,
                   'max_cobertura_factivel': max(v['cobertura'] for v in aval_fact)}
# Amostra QAOA (k=7, p=1, ideal): valor médio dos portfólios factíveis amostrados.
amostra = []
for r in [x for x in EXP if x['controles'] == 7 and x['p'] == 1 and x['ambiente'] == 'ideal']:
    vs, ws = [], []
    for m in ler_medicoes(r):
        i = int(m['b'], 2)
        if c7['feas'][i]:
            vs.append(c7['V'][i])
            ws.append(m['s'])
    amostra.append(float(np.average(vs, weights=ws)))
metricas['ods']['valor_medio_amostra_factivel_QAOA'] = float(np.mean(amostra))

# Campos mínimos de reprodutibilidade (seção 26 do enunciado), um registro por execução.
with Path(__file__).with_name('reprodutibilidade.csv').open('w', newline='', encoding='utf-8') as f:
    w = csv.writer(f)
    w.writerow(['ods', 'problem', 'instance', 'number_of_variables', 'number_of_auxiliary', 'number_of_qubits',
                'penalty_lambda', 'p', 'gamma', 'beta', 'optimizer', 'optimizer_iterations', 'shots', 'backend',
                'seed', 'optimization_level', 'coupling_map', 'basis_gates', 'arquivo'])
    for r in EXP:
        ch = min(r['otimizacoes'], key=lambda o: o['energia_final'])
        amb = 'AerSimulator(statevector)+NoiseModel sintético' if r['ambiente'] != 'ideal' \
            else 'statevector NumPy (validado contra Qiskit) + amostragem multinomial'
        w.writerow(['ODS 16', 'mochila 0-1: seleção de controles CIS sob orçamento', f"prefixo_{r['controles']}_B{instancia(r['controles'])['orcamento']}",
                    r['controles'], r['auxiliares'], r['qubits'], r['rho'], r['p'],
                    json.dumps(ch['finais'][:r['p']]), json.dumps(ch['finais'][r['p']:]),
                    'COBYLA (rhobeg=1.0, tol=1e-5, 2 inícios x 150 avaliações)',
                    sum(o['avaliacoes'] for o in r['otimizacoes']), r['shots'], amb, r['seed'], 1,
                    'linear', 'rz,sx,x,cx', str(pasta(r).relative_to(RAIZ) / 'resultado.json')])

(Path(__file__).with_name('metricas_derivadas.json')).write_text(
    json.dumps(metricas, indent=2, ensure_ascii=False, default=float), encoding='utf-8')

# ------------------------------------------------------------------ figuras
ks = list(range(3, 8))


def salvar(fig, nome):
    fig.savefig(FIG / f'{nome}.pdf')
    fig.savefig(FIG / f'{nome}.png')
    plt.close(fig)


# 1. Escalabilidade (seis painéis exigidos + referência uniforme).
fig, ax = plt.subplots(2, 3, figsize=(7.2, 4.6))
qb = [metricas['instancias'][k]['qubits'] for k in ks]
ax[0, 0].plot(ks, qb, 'o-', color=AZUL, lw=2, ms=5, label='qubits (n + M)')
ax[0, 0].plot(ks, ks, 's--', color=LARANJA, lw=1.5, ms=4, label='variáveis de decisão (n)')
ax[0, 0].set(title='Qubits', xlabel='Controles (n)', ylim=(0, 12))
ax[0, 0].legend(fontsize=7, loc='lower right')
for col, chave, tit in [(1, 'profundidade', 'Profundidade do circuito'), (2, 'gates_2q', 'Gates de dois qubits')]:
    lg = [ms(grupo(k), lambda e: e['logico'][chave]) for k in ks]
    tr = [ms(grupo(k), lambda e: e['transpilado'][chave]) for k in ks]
    ax[0, col].errorbar(ks, [m for m, _ in tr], yerr=[s for _, s in tr], fmt='o-', color=AZUL, lw=2, ms=5, capsize=2, label='transpilado')
    ax[0, col].plot(ks, [m for m, _ in lg], 's--', color=LARANJA, lw=1.5, ms=4, label='lógico')
    ax[0, col].set(title=tit, xlabel='Controles (n)')
    ax[0, col].legend(fontsize=7)
for col, chave, tit, uni in [(0, 'Popt', r'$P_{opt}$', 'Popt_uniforme'), (1, 'Pfeas', r'$P_{feas}$', 'Pfeas_uniforme')]:
    v = [ms(grupo(k), lambda e: e[chave]) for k in ks]
    ax[1, col].errorbar(ks, [m for m, _ in v], yerr=[s for _, s in v], fmt='o-', color=AZUL, lw=2, ms=5, capsize=2, label='QAOA p=1')
    ax[1, col].plot(ks, [metricas['instancias'][k][uni] for k in ks], 's--', color=LARANJA, lw=1.5, ms=4, label='amostragem uniforme')
    ax[1, col].set(title=tit, xlabel='Controles (n)')
    ax[1, col].legend(fontsize=7, loc='upper right' if chave == 'Popt' else 'lower left')
ax[1, 0].set_yscale('log')
ax[1, 1].set_ylim(0, 1)
to = [ms(grupo(k), lambda e: e['otimizacao_s']) for k in ks]
te = [ms(grupo(k), lambda e: e['execucao_s']) for k in ks]
ax[1, 2].errorbar(ks, [m for m, _ in te], yerr=[s for _, s in te], fmt='o-', color=AZUL, lw=2, ms=5, capsize=2, label='execução total')
ax[1, 2].errorbar(ks, [m for m, _ in to], yerr=[s for _, s in to], fmt='s--', color=LARANJA, lw=1.5, ms=4, capsize=2, label='otimização')
ax[1, 2].set(title='Tempo (s)', xlabel='Controles (n)', ylim=(0, None))
ax[1, 2].legend(fontsize=7)
for a_ in ax.flat:
    a_.set_xticks(ks)
fig.tight_layout()
salvar(fig, 'escalabilidade')

# 2. Distribuição por portfólio decodificado (n=7, p=1, semente 42, ideal).
r = [x for x in EXP if x['controles'] == 7 and x['p'] == 1 and x['ambiente'] == 'ideal' and x['seed'] == 42][0]
port = defaultdict(int)
for m in ler_medicoes(r):
    i = int(m['b'], 2)
    port[tuple(c7['bits'][i, :7].astype(int))] += m['s']
lista = []
for t in [tuple((mm >> i) & 1 for i in range(7)) for mm in range(128)]:
    x = np.array(t)
    lista.append((x @ a7 <= B7, x @ R7, port.get(t, 0), t))
fact = sorted([l for l in lista if l[0]], key=lambda l: -l[1])
infa = sorted([l for l in lista if not l[0]], key=lambda l: -l[1])
fig, ax = plt.subplots(figsize=(7.2, 2.9))
xs = np.arange(len(fact) + len(infa))
cores = [AQUA if np.isclose(l[1], otimo['valor']) else AZUL for l in fact] + [LARANJA] * len(infa)
ax.bar(xs, [l[2] for l in fact + infa], color=cores, width=0.8, edgecolor='white', linewidth=0.4)
ax.axhline(2048 / 128, color=TEXTO2, ls='--', lw=1)
ax.text(len(xs) - 1, 2048 / 128 + 1, 'uniforme (16 shots/portfólio)', ha='right', va='bottom', fontsize=7, color=TEXTO2)
ax.axvline(len(fact) - 0.5, color=TEXTO2, lw=0.8)
ax.text(len(fact) / 2, ax.get_ylim()[1] * 0.93, f'{len(fact)} portfólios factíveis\n(ordenados por valor $V(x)$)', ha='center', va='top', fontsize=7.5, color=TEXTO)
ax.text(len(fact) + len(infa) / 2, ax.get_ylim()[1] * 0.93, f'{len(infa)} portfólios inviáveis', ha='center', va='top', fontsize=7.5, color=TEXTO)
io = [i for i, l in enumerate(fact) if np.isclose(l[1], otimo['valor'])][0]
ax.annotate(f'ótimo CIS-1+2+10\n{fact[io][2]} shots', xy=(io, fact[io][2]), xytext=(io + 6, fact[io][2] + 18),
            fontsize=7.5, color=TEXTO, arrowprops=dict(arrowstyle='-', color=TEXTO2, lw=0.8))
ax.set(xlabel='Portfólio decodificado (soma sobre as 16 configurações de folga)', ylabel='Shots (de 2048)', xticks=[])
ax.grid(axis='x', visible=False)
fig.tight_layout()
salvar(fig, 'histograma_portfolios_n7')

# 3. Influência de p (n=7).
ps = [1, 2, 3]
fig, ax = plt.subplots(1, 4, figsize=(7.2, 2.3))
specs = [('Popt', r'$P_{opt}$', lambda e: e['Popt_exata']), ('Pfeas', r'$P_{feas}$', lambda e: e['Pfeas_exata']),
         ('2q', 'Gates 2q transpilados', lambda e: e['transpilado']['gates_2q']), ('t', 'Tempo de otimização (s)', lambda e: e['otimizacao_s'])]
for a_, (_, tit, f) in zip(ax, specs):
    v = [ms(grupo(7, p), f) for p in ps]
    a_.bar(ps, [m for m, _ in v], yerr=[s for _, s in v], color=AZUL, width=0.6, capsize=2, edgecolor='white')
    a_.set(title=tit, xlabel='p', xticks=ps)
ax[0].axhline(metricas['instancias'][7]['Popt_uniforme'], color=LARANJA, ls='--', lw=1.2)
ax[0].text(3.45, metricas['instancias'][7]['Popt_uniforme'], 'uniforme', fontsize=7, color=TEXTO2, va='center')
ax[0].set_xlim(0.5, 4.3)
ax[1].set_ylim(0, 1)
fig.tight_layout()
salvar(fig, 'influencia_p_n7')

# 4. Ideal vs ruído: n=3 (baseline) e n=7 (QAOA completo do estudo de redução).
fig, ax = plt.subplots(1, 2, figsize=(7.2, 2.5))
id3, ru3 = grupo(3), grupo(3, 1, 'ruido_sintetico')
p7 = [m for m in maiores if m['instancia'] == 'prefixo_7']
dados = {
    r'$P_{opt}$': [ms(id3, lambda e: e['Popt'])[0], ms(ru3, lambda e: e['Popt'])[0],
                   np.mean([m['Popt_shots'] for m in p7]), np.mean([m['ruido']['Popt'] for m in p7])],
    r'$P_{feas}$': [ms(id3, lambda e: e['Pfeas'])[0], ms(ru3, lambda e: e['Pfeas'])[0],
                    np.mean([m['Pfeas_shots'] for m in p7]), np.mean([m['ruido']['Pfeas'] for m in p7])],
}
for a_, (tit, v) in zip(ax, dados.items()):
    x = np.array([0, 1])
    a_.bar(x - 0.19, [v[0], v[2]], 0.36, color=AZUL, label='ideal', edgecolor='white')
    a_.bar(x + 0.19, [v[1], v[3]], 0.36, color=LARANJA, label='ruído sintético', edgecolor='white')
    for xi, (vi, vr) in zip(x, [(v[0], v[1]), (v[2], v[3])]):
        a_.text(xi - 0.19, vi, f'{vi:.3f}', ha='center', va='bottom', fontsize=7, color=TEXTO)
        a_.text(xi + 0.19, vr, f'{vr:.3f}', ha='center', va='bottom', fontsize=7, color=TEXTO)
    a_.set(title=tit, xticks=x, xticklabels=['3 controles (5 qubits)', '7 controles (11 qubits)'])
ax[1].set_ylim(0, 1)
ax[0].legend(fontsize=7, loc='upper right')
fig.tight_layout()
salvar(fig, 'ruido')

# 5. Cenários de referência ODS.
nomes = list(cenarios)
fig, ax = plt.subplots(1, 2, figsize=(7.2, 2.6), sharey=True)
y = np.arange(len(nomes))[::-1]
for a_, chave, tit in [(ax[0], 'valor', 'Valor de segurança $V(x)$'), (ax[1], 'cobertura', 'Cobertura ponderada ATT&CK $A(x)$')]:
    vals = [cenarios[nm][chave] for nm in nomes]
    a_.barh(y, vals, color=[AZUL] * (len(nomes) - 1) + [AQUA], height=0.6, edgecolor='white')
    for yi, vi in zip(y, vals):
        a_.text(vi, yi, f' {vi:.3f}', va='center', fontsize=7, color=TEXTO)
    a_.set(title=tit)
    a_.grid(axis='y', visible=False)
ax[1].axvline(D['cobertura_minima'], color=TEXTO2, ls='--', lw=1)
ax[0].axvline(D['valor_minimo'], color=TEXTO2, ls='--', lw=1)
ax[0].set_yticks(y, nomes, fontsize=7.5)
ax[0].set_xlim(0, 2.25)
ax[1].set_xlim(0, 0.85)
fig.tight_layout()
salvar(fig, 'cenarios_ods')

# 7. Comparação de desempenho: exato (DP) × QAOA × heurística gulosa × amostragem aleatória.
AMARELO = '#f2a600'


def n95(p):
    return math.ceil(math.log(0.05) / math.log1p(-p))


desempenho = []
for k in ks:
    c = cache[k]
    Rk, ak, Bk = c['R'], c['a'][:k], c['inst']['orcamento']
    vstar = metricas['instancias'][k]['valor_otimo']
    sel, usado = [], 0
    for i in sorted(range(k), key=lambda i: -Rk[i] / ak[i]):
        if usado + ak[i] <= Bk:
            sel.append(i)
            usado += ak[i]
    portfolios = [[i for i in range(k) if (m >> i) & 1] for m in range(2 ** k)]
    valores_fact = [sum(Rk[i] for i in s) for s in portfolios if sum(ak[i] for i in s) <= Bk]
    g = grupo(k)
    media_amostras = []
    for r in [x for x in EXP if x['controles'] == k and x['p'] == 1 and x['ambiente'] == 'ideal']:
        vs, ws = [], []
        for m in ler_medicoes(r):
            i = int(m['b'], 2)
            if c['feas'][i]:
                vs.append(c['V'][i])
                ws.append(m['s'])
        media_amostras.append(float(np.average(vs, weights=ws)))
    popt = float(np.mean([e['Popt_exata'] for e in g]))
    punif = metricas['instancias'][k]['Popt_uniforme']
    tdp = float(np.mean([json.loads((RAIZ / 'resultados_reducao' / f'prefixo_{k}_seed{s}_qaoa_completo' /
                                     'resultado.json').read_text())['tempo_referencia_classica_s'] for s in (42, 43, 44)]))
    desempenho.append({
        'controles': k, 'qubits': metricas['instancias'][k]['qubits'],
        'qualidade_exata_DP': 1.0,
        'qualidade_melhor_amostra_QAOA': float(np.mean([e['melhor_factivel_valor'] for e in g]) / vstar),
        'qualidade_guloso_valor_custo': float(sum(Rk[i] for i in sel) / vstar),
        'qualidade_media_amostras_factiveis_QAOA': float(np.mean(media_amostras) / vstar),
        'qualidade_media_portfolio_factivel_aleatorio': float(np.mean(valores_fact) / vstar),
        'Popt_QAOA': popt, 'Popt_uniforme': punif, 'N95_QAOA': n95(popt), 'N95_uniforme': n95(punif),
        'tempo_DP_s': tdp, 'tempo_QAOA_otimizacao_s': float(np.mean([e['otimizacao_s'] for e in g])),
        'tempo_QAOA_execucao_s': float(np.mean([e['execucao_s'] for e in g])),
    })
with Path(__file__).with_name('comparacao_desempenho.csv').open('w', newline='', encoding='utf-8') as f:
    w = csv.DictWriter(f, fieldnames=list(desempenho[0]))
    w.writeheader()
    w.writerows(desempenho)


def serie(chave):
    return [d[chave] for d in desempenho]


fig, ax = plt.subplots(2, 2, figsize=(7.2, 5.4))
a_ = ax[0, 0]
a_.plot(ks, serie('qualidade_exata_DP'), '-', color=AQUA, lw=2.5, label='Exato (programação dinâmica)')
a_.plot(ks, serie('qualidade_melhor_amostra_QAOA'), 'o', color=AZUL, ms=8, label='QAOA: melhor de 2048 shots')
a_.plot(ks, serie('qualidade_guloso_valor_custo'), 's--', color=AMARELO, lw=1.5, ms=6, label='Heurística gulosa (valor/custo)')
a_.plot(ks, serie('qualidade_media_portfolio_factivel_aleatorio'), '^--', color=LARANJA, lw=1.5, ms=6,
        label='Portfólio factível aleatório (média)')
a_.plot(ks, serie('qualidade_media_amostras_factiveis_QAOA'), 'o:', color=AZUL, lw=1.5, ms=6, mfc='white',
        label='QAOA: amostra factível típica (média)')
a_.set(title='Qualidade da decisão ($V/V^*$)', xlabel='Controles (n)', ylim=(0.35, 1.62), yticks=[0.4, 0.6, 0.8, 1.0])
a_.legend(fontsize=6.3, loc='upper center', ncol=2, columnspacing=0.8, handlelength=2.2)
a_ = ax[0, 1]
a_.plot(ks, serie('Popt_QAOA'), 'o-', color=AZUL, lw=2, ms=6, label='QAOA p=1')
a_.plot(ks, serie('Popt_uniforme'), 's--', color=LARANJA, lw=1.5, ms=5, label='Amostragem aleatória')
a_.set(title='Probabilidade de amostrar o ótimo', xlabel='Controles (n)', yscale='log')
a_.legend(fontsize=7, loc='upper right')
a_ = ax[1, 0]
a_.plot(ks, serie('N95_QAOA'), 'o-', color=AZUL, lw=2, ms=6, label='QAOA p=1')
a_.plot(ks, serie('N95_uniforme'), 's--', color=LARANJA, lw=1.5, ms=5, label='Amostragem aleatória')
a_.axhline(2048, color=TEXTO2, ls='--', lw=1)
a_.text(3, 2048 * 1.12, 'shots usados (2048)', fontsize=7, color=TEXTO2)
a_.set(title='Shots para 95% de chance de ver o ótimo', xlabel='Controles (n)', yscale='log', ylim=(8, 6000))
a_.legend(fontsize=7, loc='lower right')
a_ = ax[1, 1]
a_.plot(ks, serie('tempo_QAOA_execucao_s'), 'o-', color=AZUL, lw=2, ms=6, label='QAOA: execução completa (simulada)')
a_.plot(ks, serie('tempo_QAOA_otimizacao_s'), 'o:', color=AZUL, lw=1.5, ms=6, mfc='white', label='QAOA: otimização de (γ, β)')
a_.plot(ks, serie('tempo_DP_s'), 'D-', color=AQUA, lw=2, ms=5, label='Exato (programação dinâmica)')
a_.set(title='Tempo (s)', xlabel='Controles (n)', yscale='log', ylim=(2e-5, 5))
a_.legend(fontsize=6.5, loc='center right')
for a_ in ax.flat:
    a_.set_xticks(ks)
fig.tight_layout()
salvar(fig, 'comparacao_desempenho')

# 6. Circuito lógico da menor instância (3 controles, p=1).
r3 = [x for x in EXP if x['controles'] == 3 and x['p'] == 1 and x['ambiente'] == 'ideal' and x['seed'] == 42][0]
c3 = cache[3]
ch = min(r3['otimizacoes'], key=lambda o: o['energia_final'])
qc = circuito(c3['h'], c3['J'], c3['C'], np.array(ch['finais']), c3['E'])
qc.measure_all()
fig = qc.draw(output='mpl', fold=24, style={'name': 'bw', 'fontsize': 11, 'subfontsize': 9})
fig.savefig(FIG / 'circuito_n3_p1.pdf', bbox_inches='tight')
fig.savefig(FIG / 'circuito_n3_p1.png', bbox_inches='tight', dpi=200)
plt.close(fig)
# Cópias de figuras já existentes, para a pasta do relatório compilar sozinha (ex.: Overleaf).
import shutil  # noqa: E402
for origem, destino in [('resultados/n3_p1_rep0_ideal/energia.png', 'energia_n3_p1.png'),
                        ('resultados/n7_p1_rep0_ideal/energia.png', 'energia_n7_p1.png'),
                        ('graficos_evolucao/01_evolucao_7_controles.png', 'evolucao_7_controles.png'),
                        ('graficos_evolucao/04_sucesso_metodos.png', 'sucesso_metodos.png')]:
    shutil.copyfile(RAIZ / origem, FIG / destino)
print('Figuras em', FIG)
print('Métricas em', Path(__file__).with_name('metricas_derivadas.json'))

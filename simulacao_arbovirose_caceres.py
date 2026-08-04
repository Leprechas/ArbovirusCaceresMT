#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Modelo SEIR-SEI para co-circulacao de dengue e chikungunya
Caceres - MT, 2023-2026

Escopo: modelagem + simulacao numerica.
Calibracao por minimos quadrados (ajuste qualitativo), sem inferencia
estatistica formal.

Dados: SINAN/DATASUS, casos provaveis por semana epidemiologica de inicio
de sintomas, municipio de residencia 510250 (Caceres-MT).
Extracao: julho de 2026.

Requer: numpy, scipy, matplotlib
Uso:    python3 simulacao_arbovirose_caceres.py
"""

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import least_squares
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

np.random.seed(42)

# =====================================================================
# 1. DADOS
# =====================================================================

def _serie(pares, n=52):
    """Monta vetor de 52 semanas a partir de pares (semana, casos)."""
    v = np.zeros(n)
    for se, x in pares:
        v[se - 1] = x
    return v

# --- Dengue, casos provaveis por semana epidemiologica ---
DEN = {
    2023: _serie([(1,8),(2,6),(3,4),(4,7),(5,12),(6,19),(7,21),(8,18),(9,33),
        (10,27),(11,41),(12,42),(13,50),(14,42),(15,52),(16,35),(17,27),(18,24),
        (19,43),(20,19),(21,21),(22,13),(23,5),(24,7),(25,8),(26,1),(28,1),(29,3),
        (30,4),(31,4),(32,7),(33,2),(34,1),(35,1),(36,2),(37,4),(38,1),(39,1),
        (40,2),(43,1),(44,1),(45,1),(46,1),(49,1),(50,1)]),
    2024: _serie([(1,1),(2,7),(3,2),(4,5),(5,1),(6,2),(7,11),(8,9),(9,12),(10,15),
        (11,22),(12,31),(13,57),(14,75),(15,60),(16,126),(17,112),(18,371),(19,412),
        (20,286),(21,226),(22,121),(23,175),(24,130),(25,143),(26,94),(27,72),
        (28,25),(29,23),(30,22),(31,17),(32,3),(33,2),(34,3),(35,11),(36,3),(38,2),
        (39,2),(40,1),(41,4),(42,2),(43,3),(44,3),(45,4),(46,4),(47,4),(48,6),
        (49,14),(50,38),(51,47),(52,40)]),
    2025: _serie([(1,95),(2,108),(3,109),(4,104),(5,116),(6,147),(7,127),(8,126),
        (9,85),(10,71),(11,76),(12,63),(13,57),(14,54),(15,45),(16,59),(17,54),
        (18,54),(19,67),(20,36),(21,22),(22,11),(23,11),(24,6),(25,8),(26,12),
        (27,8),(28,6),(29,4),(30,1),(31,4),(32,1),(33,8),(34,4),(35,3),(36,5),
        (37,5),(38,7),(39,7),(40,6),(41,10),(42,5),(43,5),(44,4),(45,6),(46,4),
        (47,2),(48,5),(49,8),(50,6),(51,2),(52,1)]),
    2026: _serie([(1,9),(2,11),(3,9),(4,17),(5,7),(6,11),(7,14),(8,9),(9,9),(10,19),
        (11,31),(12,30),(13,32),(14,19),(15,9),(16,10),(17,6),(18,5),(19,5),(20,4),
        (21,8),(22,13),(23,4),(24,9),(25,8),(26,9),(27,8),(28,8),(29,5)]),
}

# --- Chikungunya, casos por semana epidemiologica ---
CHI = {
    2023: _serie([(12,1),(21,1)]),
    2024: _serie([(1,1),(3,1),(6,3),(7,5),(8,11),(9,21),(10,37),(11,71),(12,91),
        (13,96),(14,122),(15,125),(16,198),(17,364),(18,494),(19,463),(20,353),
        (21,263),(22,138),(23,205),(24,167),(25,160),(26,106),(27,77),(28,28),
        (29,25),(30,23),(31,12),(32,3),(33,2),(34,4),(35,6),(36,2),(37,1),(38,3),
        (40,2),(41,1),(42,2),(44,2),(45,4),(46,2),(47,2),(48,2),(49,9),(50,22),
        (51,26),(52,15)]),
    2025: _serie([(1,52),(2,69),(3,67),(4,62),(5,78),(6,121),(7,76),(8,92),(9,46),
        (10,46),(11,40),(12,28),(13,22),(14,42),(15,18),(16,28),(17,33),(18,30),
        (19,35),(20,25),(21,10),(22,8),(23,4),(24,6),(25,4),(26,7),(27,5),(28,4),
        (29,1),(30,1),(31,2),(32,1),(33,3),(35,3),(36,1),(38,2),(39,3),(40,3),
        (41,5),(42,1),(43,1),(48,1),(49,2),(50,1),(52,1)]),
    2026: _serie([(1,2),(2,2),(3,3),(4,7),(5,2),(6,4),(7,1),(8,3),(9,2),(10,5),
        (11,3),(12,8),(13,8),(15,1),(16,4),(17,2),(18,3),(19,2),(20,1),(21,3),
        (22,1),(25,1),(26,3),(27,3),(28,5)]),
}

N_SEM = {2023: 52, 2024: 52, 2025: 52, 2026: 29}   # 2026 ate a SE29

# Serie completa (figura descritiva)
ANOS_TODOS = [2023, 2024, 2025, 2026]
y_den_full = np.concatenate([DEN[a][:N_SEM[a]] for a in ANOS_TODOS])
y_chi_full = np.concatenate([CHI[a][:N_SEM[a]] for a in ANOS_TODOS])

# Janela de simulacao: 2024-SE01 a 2026-SE29.
# 2023 fica de fora: a escalada da dengue de 2023 para 2024 depende de
# substituicao sorotipica, mecanismo que o modelo de cepa unica nao
# reproduz (campo sorotipo indisponivel no SINAN para o municipio).
ANOS = [2024, 2025, 2026]
y_den = np.concatenate([DEN[a][:N_SEM[a]] for a in ANOS])
y_chi = np.concatenate([CHI[a][:N_SEM[a]] for a in ANOS])
n_obs = len(y_den)
t_sem = np.arange(n_obs)                 # indice de semana desde 2024-SE01
t_dias = t_sem * 7.0                     # tempo em dias

# Populacao humana: IBGE, censo 2022 (89.681) e estimativa 2025 (91.767),
# interpolacao geometrica (0,769% a.a.). Constante no modelo (H2).
N_H = 91066.0

# =====================================================================
# 2. PARAMETROS FIXADOS (literatura) -- CONFERIR NAS FONTES PRIMARIAS
# =====================================================================

PAR_FIX = dict(
    # --- FONTES ---
    # [MS-DENV] Ministerio da Saude / Guia de vigilancia: dengue.
    #           PII humano 4-10 d; viremia de 1 dia antes dos sintomas ate o
    #           5o dia de doenca (~6 d); PIE no vetor 8-12 d.
    # [MS-CHIKV] Ministerio da Saude. Chikungunya: manejo clinico. 2. ed.
    #           Brasilia, 2024. ISBN 978-65-5993-705-9, p. 5:
    #           PII humano media 3-7 d (1-12 d); PIE no vetor media 10 d;
    #           viremia humana ate 10 d, iniciando 2 d antes dos sintomas.
    b        = 0.5,        # picadas/mosquito/dia -- NAO IDENTIFICAVEL:
                           # entra sempre como b*beta, e os beta sao calibrados.
                           # Qualquer valor e absorvido pelas probabilidades.
    sig_HD   = 1 / 7.0,    # 1/PII humano, DENV   (4-10 d)   [MS-DENV]
    sig_HC   = 1 / 5.0,    # 1/PII humano, CHIKV  (3-7 d)    [MS-CHIKV]
    gam_D    = 1 / 6.0,    # 1/viremia humana, DENV          [MS-DENV]
    gam_C    = 1 / 10.0,   # 1/viremia humana, CHIKV         [MS-CHIKV]
    # [MACIEL2011] Maciel-de-Freitas R, Koella JC, Lourenco-de-Oliveira R.
    #           Lower survival rate, longevity and fecundity of Aedes aegypti
    #           females orally challenged with dengue virus serotype 2.
    #           Trans R Soc Trop Med Hyg 2011;105(8):452-458.
    #           Controles 42,7 d; infectados 26,3 d; expostos-negativos 22,1 d.
    #           80,3% dos infectados vivos no 14o dia pos-infeccao.
    # Mortalidade DIFERENCIADA: infectar reduz a longevidade do vetor.
    # ESCALA DE CAMPO, nao de laboratorio. [MACIEL2011] mediu 42,7 d
    # (controles) e 26,3 d (infectados) em insetario; os proprios autores
    # observam que "no 30o dia a maioria dos mosquitos ja morreu em
    # condicoes de campo". Adota-se aqui a RAZAO medida no artigo
    # (26,3/42,7 = 0,62), aplicada a uma longevidade de campo compativel
    # com estudos de marcacao-soltura-recaptura. CONFERIR em:
    #   Maciel-de-Freitas R, Codeco CT, Lourenco-de-Oliveira R. Daily
    #   survival rates and dispersal of Aedes aegypti females in Rio de
    #   Janeiro. Am J Trop Med Hyg 2007;76:659-665.
    mu_V     = 1 / 10.0,   # vetor SUSCETIVEL, campo
    mu_VI    = 1 / 6.2,    # vetor INFECTADO, campo (= 10 x 0,62)
    sig_VD   = 1 / 10.0,   # 1/PIE no vetor, DENV  (8-12 d)  [MS-DENV]
    sig_VC   = 1 / 10.0,   # 1/PIE no vetor, CHIKV (media 10 d) [MS-CHIKV]
)

# Introducao do chikungunya: inicio de 2024 (dia 0 = 2024-SE01).
# Entre 2017 e 2023 foram notificados 39 casos em sete anos; em 2024, 3.770.
T_INTRO_C = 21.0

# =====================================================================
# 3. SISTEMA DE EDOs
# =====================================================================
# Estado: [S_D,E_D,I_D,R_D, S_C,E_C,I_C,R_C, S_V,E_VD,I_VD,E_VC,I_VC]

IDX = dict(S_D=0, E_D=1, I_D=2, R_D=3, S_C=4, E_C=5, I_C=6, R_C=7,
           S_V=8, E_VD=9, I_VD=10, E_VC=11, I_VC=12)


def recrutamento(t, mu_V, m, eps, phi):
    """Recrutamento vetorial com forcante sazonal anual."""
    return mu_V * m * N_H * (1.0 + eps * np.cos(2 * np.pi * (t - phi) / 365.0))


def edo(t, y, p):
    S_D, E_D, I_D, R_D, S_C, E_C, I_C, R_C, S_V, E_VD, I_VD, E_VC, I_VC = y
    f = PAR_FIX
    b = f["b"]

    lam_HD = b * p["bH_D"] * I_VD / N_H
    lam_HC = b * p["bH_C"] * I_VC / N_H
    lam_VD = b * p["bV_D"] * I_D / N_H
    lam_VC = b * p["bV_C"] * I_C / N_H

    dS_D = -lam_HD * S_D
    dE_D = lam_HD * S_D - f["sig_HD"] * E_D
    dI_D = f["sig_HD"] * E_D - f["gam_D"] * I_D
    dR_D = f["gam_D"] * I_D

    dS_C = -lam_HC * S_C
    dE_C = lam_HC * S_C - f["sig_HC"] * E_C
    dI_C = f["sig_HC"] * E_C - f["gam_C"] * I_C
    dR_C = f["gam_C"] * I_C

    Lam = recrutamento(t, f["mu_V"], p["m"], p["eps"], p["phi"])
    muI = f["mu_VI"]                     # vetor infectado morre mais cedo
    dS_V  = Lam - (lam_VD + lam_VC) * S_V - f["mu_V"] * S_V
    dE_VD = lam_VD * S_V - (f["sig_VD"] + muI) * E_VD
    dI_VD = f["sig_VD"] * E_VD - muI * I_VD
    dE_VC = lam_VC * S_V - (f["sig_VC"] + muI) * E_VC
    dI_VC = f["sig_VC"] * E_VC - muI * I_VC

    return [dS_D, dE_D, dI_D, dR_D, dS_C, dE_C, dI_C, dR_C,
            dS_V, dE_VD, dI_VD, dE_VC, dI_VC]


def simular(p, t_final=None, n_pontos=None):
    """Integra o sistema em duas fases (introducao do CHIKV em T_INTRO_C)."""
    if t_final is None:
        t_final = t_dias[-1] + 7.0
    NV0 = p["m"] * N_H

    y0 = np.zeros(13)
    y0[IDX["S_D"]] = p["fS_D0"] * N_H
    y0[IDX["E_D"]] = p["semente_D"]
    y0[IDX["R_D"]] = (1 - p["fS_D0"]) * N_H - p["semente_D"]
    y0[IDX["S_C"]] = N_H                    # R_C(0) = 0  (solo virgem)
    y0[IDX["S_V"]] = NV0

    t_eval = np.linspace(0, t_final, n_pontos) if n_pontos else None
    opts = dict(method="LSODA", rtol=1e-7, atol=1e-7, args=(p,))

    if T_INTRO_C <= 0 or T_INTRO_C >= t_final:
        return solve_ivp(edo, (0, t_final), y0, t_eval=t_eval, **opts)

    s1 = solve_ivp(edo, (0, T_INTRO_C), y0, **opts)
    y1 = s1.y[:, -1].copy()
    y1[IDX["E_C"]] += p["semente_C"]        # introducao do CHIKV
    y1[IDX["S_C"]] -= p["semente_C"]

    if t_eval is None:
        t_a = np.arange(0, T_INTRO_C, 1.0)
        t_b = np.arange(T_INTRO_C, t_final + 1.0, 1.0)
    else:
        t_a = t_eval[t_eval < T_INTRO_C]
        t_b = t_eval[t_eval >= T_INTRO_C]

    sa = solve_ivp(edo, (0, T_INTRO_C), y0, t_eval=t_a, **opts)
    sb = solve_ivp(edo, (T_INTRO_C, t_final), y1, t_eval=t_b, **opts)

    class _S:
        pass
    s = _S()
    s.t = np.concatenate([sa.t, sb.t])
    s.y = np.concatenate([sa.y, sb.y], axis=1)
    return s


def incidencia_semanal(p):
    """Fluxo E->I acumulado por semana, para cada virus."""
    t_fim = t_dias[-1] + 7.0
    sol = simular(p, t_final=t_fim, n_pontos=int(t_fim) + 1)
    f = PAR_FIX
    fluxo_D = f["sig_HD"] * sol.y[IDX["E_D"]]
    fluxo_C = f["sig_HC"] * sol.y[IDX["E_C"]]

    inc_D = np.zeros(n_obs)
    inc_C = np.zeros(n_obs)
    for k in range(n_obs):
        a, b_ = int(k * 7), int((k + 1) * 7)
        inc_D[k] = np.trapezoid(fluxo_D[a:b_ + 1], sol.t[a:b_ + 1])
        inc_C[k] = np.trapezoid(fluxo_C[a:b_ + 1], sol.t[a:b_ + 1])
    return inc_D, inc_C, sol

# =====================================================================
# 4. NUMERO BASICO DE REPRODUCAO
# =====================================================================

def R0(virus, p):
    """R0 pela matriz de proxima geracao, no equilibrio livre de doenca."""
    f = PAR_FIX
    if virus == "D":
        bH, bV, gam, sig_V = p["bH_D"], p["bV_D"], f["gam_D"], f["sig_VD"]
    else:
        bH, bV, gam, sig_V = p["bH_C"], p["bV_C"], f["gam_C"], f["sig_VC"]
    # a mortalidade que importa para a transmissao e a do vetor INFECTADO
    mu = f["mu_VI"]
    sobrev_PIE = sig_V / (sig_V + mu)
    return np.sqrt(f["b"] ** 2 * p["m"] * bH * bV / (gam * mu) * sobrev_PIE)


def sensibilidade_R0(virus, p, h=1e-4):
    """Indices normalizados de sensibilidade: (dR0/dq)(q/R0)."""
    base = R0(virus, p)
    idx = {}
    for nome in ["b", "mu_VI", "gam_D" if virus == "D" else "gam_C",
                 "sig_VD" if virus == "D" else "sig_VC"]:
        q0 = PAR_FIX[nome]
        PAR_FIX[nome] = q0 * (1 + h)
        idx[nome] = (R0(virus, p) - base) / base / h
        PAR_FIX[nome] = q0
    for nome in ["m", "bH_D" if virus == "D" else "bH_C",
                 "bV_D" if virus == "D" else "bV_C"]:
        q0 = p[nome]
        p[nome] = q0 * (1 + h)
        idx[nome] = (R0(virus, p) - base) / base / h
        p[nome] = q0
    return idx

# =====================================================================
# 5. CALIBRACAO (minimos quadrados; ajuste qualitativo)
# =====================================================================

NOMES = ["bH_D", "bV_D", "bH_C", "bV_C", "m", "eps", "phi",
         "fS_D0", "semente_D", "semente_C", "rho_D", "rho_C"]

LIM_INF = [0.05, 0.05, 0.05, 0.05, 0.5,  0.0,   0.0, 0.20,  1.0,  1.0, 0.02, 0.02]
LIM_SUP = [0.99, 0.99, 0.99, 0.99, 15.0, 0.95, 365.0, 0.99, 500.0, 500.0, 0.60, 0.60]
X0      = [0.45, 0.45, 0.40, 0.40, 3.0,  0.55,  30.0, 0.55, 20.0,  20.0, 0.12, 0.09]


def vetor_para_dict(x):
    p = dict(zip(NOMES, x))
    return p


def residuo(x):
    p = vetor_para_dict(x)
    try:
        inc_D, inc_C, _ = incidencia_semanal(p)
    except Exception:
        return np.full(2 * n_obs, 1e3)
    if not (np.all(np.isfinite(inc_D)) and np.all(np.isfinite(inc_C))):
        return np.full(2 * n_obs, 1e3)
    # o integrador pode devolver valores levemente negativos perto de zero
    inc_D = np.clip(inc_D, 0.0, None)
    inc_C = np.clip(inc_C, 0.0, None)
    # escala raiz quadrada: estabiliza variancia de contagem sem
    # assumir um modelo de verossimilhanca
    rD = np.sqrt(p["rho_D"] * inc_D) - np.sqrt(y_den)
    rC = np.sqrt(p["rho_C"] * inc_C) - np.sqrt(y_chi)
    return np.concatenate([rD, rC])


def calibrar(n_amostras=400, n_refinos=6, semente=3, verbose=True):
    """Busca global grosseira seguida de refino local por minimos quadrados.

    A superficie de residuos tem varios minimos locais; partir de um unico
    ponto inicial converge para solucoes com R0 proximo de 1.
    """
    lo, hi = np.array(LIM_INF), np.array(LIM_SUP)
    rng = np.random.default_rng(semente)
    X = lo + rng.random((n_amostras, len(lo))) * (hi - lo)
    custo = np.array([0.5 * np.sum(residuo(x) ** 2) for x in X])

    melhor = None
    for i in np.argsort(custo)[:n_refinos]:
        r = least_squares(residuo, X[i], bounds=(lo, hi),
                          xtol=1e-9, ftol=1e-9, max_nfev=250)
        if melhor is None or r.cost < melhor.cost:
            melhor = r
    res = melhor
    p = vetor_para_dict(res.x)
    if verbose:
        print("\n--- parametros calibrados ---")
        for k in NOMES:
            print(f"  {k:>10s} = {p[k]:.4f}")
        print(f"\n  R0 dengue      = {R0('D', p):.2f}")
        print(f"  R0 chikungunya = {R0('C', p):.2f}")
        print(f"  custo final    = {res.cost:.1f}")
    return p, res

# =====================================================================
# 6. METRICAS DE ERRO
# =====================================================================

def metricas(obs, sim, limiar=1):
    """MAE, MSE, RMSE e MAPE.

    O MAPE e calculado apenas sobre semanas com pelo menos `limiar` casos
    observados: em semanas de contagem quase nula o erro relativo cresce
    sem significado epidemiologico.
    """
    e = sim - obs
    m = obs >= limiar
    return dict(
        MAE=float(np.mean(np.abs(e))),
        MSE=float(np.mean(e ** 2)),
        RMSE=float(np.sqrt(np.mean(e ** 2))),
        MAPE=float(100 * np.mean(np.abs(e[m] / obs[m]))) if m.any() else np.nan,
        n_MAPE=int(m.sum()),
    )


def prevalencia_vetorial(p):
    """Prevalencia de infeccao no vetor, (E_V+I_V)/N_V.

    Reporta em dois instantes, porque eles nao coincidem:
      - pico dos mosquitos infectados (maximo absoluto de E_V+I_V);
      - pico da transmissao humana (maximo de I_D+I_C).
    NAO usar max(E_V+I_V)/N_V ao longo do tempo: esse maximo cai na estacao
    seca, quando N_V despenca e a razao dispara por artefato.
    """
    t_fim = t_dias[-1] + 7.0
    sol = simular(p, t_final=t_fim, n_pontos=int(t_fim) + 1)
    NV = sum(sol.y[IDX[k]] for k in ["S_V", "E_VD", "I_VD", "E_VC", "I_VC"])
    inf = sum(sol.y[IDX[k]] for k in ["E_VD", "I_VD", "E_VC", "I_VC"])
    hum = sol.y[IDX["I_D"]] + sol.y[IDX["I_C"]]
    kv, kh = int(np.argmax(inf)), int(np.argmax(hum))
    return dict(no_pico_vetorial=100 * inf[kv] / NV[kv],
                no_pico_humano=100 * inf[kh] / NV[kh])


def tabela_metricas(p, limiares=(1, 30)):
    inc_D, inc_C, _ = incidencia_semanal(p)
    sim = {"dengue": p["rho_D"] * inc_D, "chikungunya": p["rho_C"] * inc_C}
    obs = {"dengue": y_den, "chikungunya": y_chi}
    linhas = []
    print(f"\n{'serie':>12s} {'limiar':>7s} {'MAE':>8s} {'MSE':>10s} "
          f"{'RMSE':>8s} {'MAPE':>8s} {'n':>5s}")
    for nome in ["dengue", "chikungunya"]:
        for L in limiares:
            m = metricas(obs[nome], sim[nome], L)
            print(f"{nome:>12s} {L:>7d} {m['MAE']:>8.2f} {m['MSE']:>10.1f} "
                  f"{m['RMSE']:>8.2f} {m['MAPE']:>7.1f}% {m['n_MAPE']:>5d}")
            linhas.append((nome, L, m))
    pv = prevalencia_vetorial(p)
    print(f"\n  prevalencia vetorial (validacao externa; campo: 2-5%):")
    print(f"    no pico dos mosquitos infectados = {pv['no_pico_vetorial']:.2f}%")
    print(f"    no pico da transmissao humana    = {pv['no_pico_humano']:.2f}%")
    print(f"\n{'serie':>12s} {'pico obs':>10s} {'pico sim':>10s} "
          f"{'total obs':>11s} {'total sim':>11s}")
    for nome in ["dengue", "chikungunya"]:
        o, s_ = obs[nome], sim[nome]
        print(f"{nome:>12s} {o.max():>7.0f} (SE{o.argmax()+1:02d}) "
              f"{s_.max():>7.0f} (SE{s_.argmax()+1:02d}) "
              f"{o.sum():>11.0f} {s_.sum():>11.0f}")
    return linhas


# =====================================================================
# 7. FIGURAS
# =====================================================================

COR_D, COR_C = "#2a78d6", "#eb6834"

# Titulos dentro da figura: uteis na tela e no notebook, redundantes no
# manuscrito (onde \caption cumpre o papel). Ajuste conforme o destino.
TITULOS = True

ROT_X = "ano epidemiologico"
ROT_Y = "casos semanais notificados"
ROTULOS = [str(a) for a in ANOS]
POS_ANO = np.cumsum([0] + [N_SEM[a] for a in ANOS])[:-1]


def _eixo_tempo(ax, rotulo_x=False):
    ax.set_xticks(POS_ANO)
    ax.set_xticklabels(ROTULOS)
    ax.set_xlim(0, n_obs)
    ax.grid(alpha=0.25, linewidth=0.6)
    if rotulo_x:
        ax.set_xlabel(ROT_X)


def _titulo(alvo, texto):
    if not TITULOS:
        return
    if hasattr(alvo, "suptitle"):
        alvo.suptitle(texto, fontsize=11, y=0.99)
    else:
        alvo.set_title(texto, fontsize=11)


def fig1_series():
    """Serie completa 2023-2026 (descritiva, alem da janela de simulacao)."""
    tt = np.arange(len(y_den_full))
    pos = np.cumsum([0] + [N_SEM[a] for a in ANOS_TODOS])[:-1]
    fig, ax = plt.subplots(figsize=(9, 3.8))
    ax.plot(tt, y_den_full, color=COR_D, lw=1.4, label="Dengue")
    ax.plot(tt, y_chi_full, color=COR_C, lw=1.4, ls="--", label="Chikungunya")
    ax.axvline(52, color="#888780", lw=0.8, ls=":")
    ax.set_xlabel(ROT_X)
    ax.set_ylabel(ROT_Y)
    ax.set_xticks(pos)
    ax.set_xticklabels([str(a) for a in ANOS_TODOS])
    ax.set_xlim(0, len(y_den_full))
    ax.grid(alpha=0.25, linewidth=0.6)
    ax.legend(frameon=False)
    _titulo(ax, "Casos notificados de dengue e chikungunya - Caceres/MT")
    fig.tight_layout()
    fig.savefig("fig1_series_observadas.png", dpi=200)
    fig.savefig("fig1_series_observadas.pdf")
    plt.close(fig)


def fig3_ajuste(p):
    inc_D, inc_C, _ = incidencia_semanal(p)
    fig, axs = plt.subplots(2, 1, figsize=(9, 6.4), sharex=True)
    dados = [("Dengue", y_den, p["rho_D"] * inc_D, COR_D),
             ("Chikungunya", y_chi, p["rho_C"] * inc_C, COR_C)]
    for ax, (nome, obs, sim, cor) in zip(axs, dados):
        ax.plot(t_sem, obs, "o", ms=2.5, color=cor, alpha=0.55,
                label="observado")
        ax.plot(t_sem, sim, color=cor, lw=1.8, label="simulado")
        ax.set_ylabel(f"{nome}\n{ROT_Y}")
        ax.legend(frameon=False)
        _eixo_tempo(ax)
    _eixo_tempo(axs[1], rotulo_x=True)
    _titulo(fig, "Incidencia semanal: simulado versus observado")
    fig.tight_layout(rect=[0, 0, 1, 0.97] if TITULOS else None)
    fig.savefig("fig3_ajuste.png", dpi=200)
    fig.savefig("fig3_ajuste.pdf")
    plt.close(fig)


def fig4_compartimentos(p):
    t_fim = t_dias[-1] + 7.0
    sol = simular(p, t_final=t_fim, n_pontos=int(t_fim) + 1)
    ts = sol.t / 7.0
    fig, axs = plt.subplots(3, 1, figsize=(9, 8.4), sharex=True)

    axs[0].plot(ts, sol.y[IDX["S_D"]] / N_H, color=COR_D, label="$S_D/N_H$")
    axs[0].plot(ts, sol.y[IDX["S_C"]] / N_H, color=COR_C, ls="--",
                label="$S_C/N_H$")
    axs[0].set_ylabel("fracao suscetivel\n(adimensional)")
    axs[0].set_ylim(0, 1.02)

    axs[1].plot(ts, sol.y[IDX["I_D"]], color=COR_D, label="$I_D$")
    axs[1].plot(ts, sol.y[IDX["I_C"]], color=COR_C, ls="--", label="$I_C$")
    axs[1].set_ylabel("infecciosos humanos\n(individuos)")

    NV = (sol.y[IDX["S_V"]] + sol.y[IDX["E_VD"]] + sol.y[IDX["I_VD"]]
          + sol.y[IDX["E_VC"]] + sol.y[IDX["I_VC"]])
    axs[2].plot(ts, NV / N_H, color="#5F5E5A", label="$N_V/N_H$ (total)")
    axs[2].plot(ts, sol.y[IDX["I_VD"]] / N_H, color=COR_D, label="$I_{VD}/N_H$")
    axs[2].plot(ts, sol.y[IDX["I_VC"]] / N_H, color=COR_C, ls="--",
                label="$I_{VC}/N_H$")
    axs[2].set_ylabel("vetores por habitante\n(adimensional)")

    for a in axs:
        a.legend(frameon=False, fontsize=9)
        _eixo_tempo(a)
    _eixo_tempo(axs[2], rotulo_x=True)
    _titulo(fig, "Dinamica dos compartimentos")
    fig.tight_layout(rect=[0, 0, 1, 0.97] if TITULOS else None)
    fig.savefig("fig4_compartimentos.png", dpi=200)
    fig.savefig("fig4_compartimentos.pdf")
    plt.close(fig)


def fig5_sensibilidade(p):
    sD, sC = sensibilidade_R0("D", p), sensibilidade_R0("C", p)
    ordem_D = ["b", "m", "bH_D", "bV_D", "gam_D", "sig_VD", "mu_VI"]
    ordem_C = ["b", "m", "bH_C", "bV_C", "gam_C", "sig_VC", "mu_VI"]
    rot = [r"$b$", r"$m$", r"$\beta_H$", r"$\beta_V$", r"$\gamma$",
           r"$\sigma_V$", r"$\mu_V$"]
    vD = [sD[k] for k in ordem_D]
    vC = [sC[k] for k in ordem_C]

    x = np.arange(len(rot))
    fig, ax = plt.subplots(figsize=(8, 4.2))
    ax.bar(x - 0.2, vD, 0.4, color=COR_D, label="dengue")
    ax.bar(x + 0.2, vC, 0.4, color=COR_C, label="chikungunya")
    ax.axhline(0, color="#888780", lw=0.8)
    ax.set_xticks(x)
    ax.set_xticklabels(rot, fontsize=13)
    ax.set_xlabel("parametro do modelo")
    ax.set_ylabel(r"indice normalizado $\Upsilon_q$")
    ax.legend(frameon=False)
    ax.grid(axis="y", alpha=0.25, linewidth=0.6)
    _titulo(ax, r"Sensibilidade de $\mathcal{R}_0$ aos parametros")
    fig.tight_layout()
    fig.savefig("fig5_sensibilidade.png", dpi=200)
    fig.savefig("fig5_sensibilidade.pdf")
    plt.close(fig)
    return sD, sC


def fig6_cenarios(p):
    """Cenarios para as DUAS doencas: 2x2 (linha = virus, coluna = cenario)."""
    fig, axs = plt.subplots(2, 2, figsize=(11, 7), sharex=True)

    fatores = [0.6, 0.8, 1.0, 1.2]
    epsilons = [0.0, 0.3, 0.6, 0.9]
    azuis = ["#B5D4F4", "#85B7EB", "#2a78d6", "#185FA5"]
    laranjas = ["#F5C4B3", "#F0997B", "#eb6834", "#993C1D"]

    # pre-computa uma vez cada cenario, aproveitando as duas doencas
    cen_m = []
    for f in fatores:
        q = dict(p); q["m"] = p["m"] * f
        iD, iC, _ = incidencia_semanal(q)
        cen_m.append((f, q["rho_D"] * iD, q["rho_C"] * iC))
    cen_e = []
    for e in epsilons:
        q = dict(p); q["eps"] = e
        iD, iC, _ = incidencia_semanal(q)
        cen_e.append((e, q["rho_D"] * iD, q["rho_C"] * iC))

    for lin, (nome, idx) in enumerate([("Dengue", 1), ("Chikungunya", 2)]):
        cores = azuis if lin == 0 else laranjas
        for (f, sD, sC), cor in zip(cen_m, cores):
            axs[lin, 0].plot(t_sem, sD if lin == 0 else sC, color=cor, lw=1.5,
                             label=f"$m$ x {f:.1f}")
        for (e, sD, sC), cor in zip(cen_e, cores):
            axs[lin, 1].plot(t_sem, sD if lin == 0 else sC, color=cor, lw=1.5,
                             label=rf"$\varepsilon$ = {e:.1f}")
        axs[lin, 0].set_ylabel(f"{nome}\n{ROT_Y}")

    axs[0, 0].set_title("(a) densidade vetorial relativa", fontsize=10)
    axs[0, 1].set_title("(b) amplitude sazonal", fontsize=10)

    for a_ in axs.ravel():
        a_.legend(frameon=False, fontsize=8)
        _eixo_tempo(a_)
    for a_ in axs[1, :]:
        _eixo_tempo(a_, rotulo_x=True)
    _titulo(fig, "Cenarios de simulacao para os dois virus")
    fig.tight_layout(rect=[0, 0, 1, 0.95] if TITULOS else None)
    fig.savefig("fig6_cenarios.png", dpi=200)
    fig.savefig("fig6_cenarios.pdf")
    plt.close(fig)


# =====================================================================
# 8. EXECUCAO
# =====================================================================

if __name__ == "__main__":
    print(f"semanas observadas: {n_obs}  |  N_H = {N_H:,.0f}")
    print(f"dengue total = {y_den.sum():.0f}   chikungunya total = {y_chi.sum():.0f}")

    fig1_series()
    print("\n[fig1] series observadas")

    p, res = calibrar()

    tabela_metricas(p)

    fig3_ajuste(p);        print("\n[fig3] ajuste x observado")
    fig4_compartimentos(p);print("[fig4] compartimentos")
    sD, sC = fig5_sensibilidade(p)
    print("[fig5] sensibilidade de R0")
    fig6_cenarios(p);      print("[fig6] cenarios")

    print("\n--- indices normalizados de sensibilidade ---")
    print(f"{'parametro':>12s} {'dengue':>9s} {'chikungunya':>12s}")
    for kd, kc in [("b","b"),("m","m"),("bH_D","bH_C"),("bV_D","bV_C"),
                   ("gam_D","gam_C"),("sig_VD","sig_VC"),("mu_VI","mu_VI")]:
        print(f"{kd:>12s} {sD[kd]:>9.3f} {sC[kc]:>12.3f}")

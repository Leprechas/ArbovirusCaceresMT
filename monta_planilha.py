#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Consolida os dados de arboviroses de Caceres-MT em XLSX + CSV."""

import os
import numpy as np
import pandas as pd
from openpyxl import Workbook
from openpyxl.styles import Font, Alignment, PatternFill, Border, Side
from openpyxl.utils import get_column_letter

FONTE = "Arial"
os.makedirs("csv", exist_ok=True)


def s(pares, n=53):
    v = [0] * n
    for se, x in pares:
        v[se - 1] = x
    return v


# ---------------------------------------------------------------- dengue semanal
DEN = {
 2014: s([(1,3),(2,1),(3,3),(4,4),(5,4),(6,4),(7,2),(8,4),(9,5),(10,6),(11,4),(13,1),(14,4),(15,6),(16,1),(17,1),(18,2),(19,4),(25,1),(26,1),(32,1),(33,3),(34,1),(39,1),(40,2),(41,1)]),
 2015: s([(11,4),(12,3),(13,5),(14,1),(16,6),(17,11),(18,4),(20,1),(21,1),(22,1),(24,1),(25,3),(26,2),(31,1),(32,4),(33,1),(34,3),(35,1),(36,2),(38,2),(40,2),(41,1),(42,2),(43,1),(45,1),(46,1),(47,7),(48,2)]),
 2016: s([(6,2),(7,1),(10,2),(14,2),(19,1),(21,2),(23,3),(24,3),(25,1),(26,1),(30,1),(45,1),(46,1),(47,1),(50,1),(51,1)]),
 2017: s([(1,7),(2,6),(3,4),(4,4),(5,3),(6,8),(7,4),(8,8),(10,5),(12,1),(13,2),(14,2),(15,1),(16,2),(22,1),(24,1)]),
 2018: s([(2,3),(3,1),(4,3),(5,4),(7,2),(8,2),(9,4),(10,3),(11,4),(44,1),(45,2),(47,2),(48,1),(49,1),(50,3)]),
 2019: s([(3,1),(4,1),(6,1),(9,2),(11,1),(13,1),(14,2),(15,2),(16,1),(18,1),(19,1),(20,1),(21,1),(22,1),(23,1),(24,3),(25,1),(26,2),(27,2),(29,1),(31,2),(35,2),(37,2),(39,2),(42,1),(46,1),(47,2),(48,3),(49,3),(50,5),(51,6),(52,8)]),
 2020: s([(1,47),(2,85),(3,101),(4,106),(5,87),(6,109),(7,86),(8,56),(9,43),(10,55),(11,29),(12,18),(13,2),(14,9),(15,11),(16,2),(17,8),(18,7),(19,7),(20,10),(21,8),(22,5),(23,4),(24,6),(25,3),(26,1),(28,1),(29,1),(30,3),(32,1),(34,2),(35,2),(39,1),(47,1),(49,1),(50,4),(51,1),(52,4),(53,3)]),
 2021: s([(2,4),(3,3),(4,5),(5,4),(6,7),(7,8),(8,4),(9,8),(10,5),(11,6),(12,7),(13,7),(14,7),(15,2),(16,3),(17,8),(18,2),(19,12),(20,5),(21,4),(22,3),(23,4),(24,4),(25,2),(26,4),(30,1),(32,1),(39,1),(49,1),(51,1)]),
 2022: s([(1,1),(2,1),(4,1),(5,2),(7,2),(8,1),(9,1),(10,4),(11,1),(12,3),(15,5),(16,4),(17,8),(18,6),(19,4),(20,4),(21,2),(22,2),(24,1),(27,1),(29,1),(33,1),(35,1),(36,1),(37,2),(40,1),(42,1),(43,1),(45,1),(46,3),(47,5),(48,1),(49,1),(51,1),(52,1)]),
 2023: s([(1,8),(2,6),(3,4),(4,7),(5,12),(6,19),(7,21),(8,18),(9,33),(10,27),(11,41),(12,42),(13,50),(14,42),(15,52),(16,35),(17,27),(18,24),(19,43),(20,19),(21,21),(22,13),(23,5),(24,7),(25,8),(26,1),(28,1),(29,3),(30,4),(31,4),(32,7),(33,2),(34,1),(35,1),(36,2),(37,4),(38,1),(39,1),(40,2),(43,1),(44,1),(45,1),(46,1),(49,1),(50,1)]),
 2024: s([(1,1),(2,7),(3,2),(4,5),(5,1),(6,2),(7,11),(8,9),(9,12),(10,15),(11,22),(12,31),(13,57),(14,75),(15,60),(16,126),(17,112),(18,371),(19,412),(20,286),(21,226),(22,121),(23,175),(24,130),(25,143),(26,94),(27,72),(28,25),(29,23),(30,22),(31,17),(32,3),(33,2),(34,3),(35,11),(36,3),(38,2),(39,2),(40,1),(41,4),(42,2),(43,3),(44,3),(45,4),(46,4),(47,4),(48,6),(49,14),(50,38),(51,47),(52,40)]),
 2025: s([(1,95),(2,108),(3,109),(4,104),(5,116),(6,147),(7,127),(8,126),(9,85),(10,71),(11,76),(12,63),(13,57),(14,54),(15,45),(16,59),(17,54),(18,54),(19,67),(20,36),(21,22),(22,11),(23,11),(24,6),(25,8),(26,12),(27,8),(28,6),(29,4),(30,1),(31,4),(32,1),(33,8),(34,4),(35,3),(36,5),(37,5),(38,7),(39,7),(40,6),(41,10),(42,5),(43,5),(44,4),(45,6),(46,4),(47,2),(48,5),(49,8),(50,6),(51,2),(52,1),(53,4)]),
 2026: s([(1,9),(2,11),(3,9),(4,17),(5,7),(6,11),(7,14),(8,9),(9,9),(10,19),(11,31),(12,30),(13,32),(14,19),(15,9),(16,10),(17,6),(18,5),(19,5),(20,4),(21,8),(22,13),(23,4),(24,9),(25,8),(26,9),(27,8),(28,8),(29,5)]),
}

CHI = {
 2017: s([(1,1),(4,1),(7,1),(8,2),(10,3),(11,2),(14,1)], 52),
 2018: s([(2,2),(3,1),(5,2),(6,1),(7,1),(8,1),(9,2),(22,1),(23,1),(24,1),(34,1)], 52),
 2019: s([(4,1),(5,1),(15,1),(16,1)], 52),
 2020: s([(3,2),(25,1)], 52),
 2021: s([(9,1),(26,1),(28,1)], 52),
 2022: s([(47,2)], 52),
 2023: s([(12,1),(21,1)], 52),
 2024: s([(1,1),(3,1),(6,3),(7,5),(8,11),(9,21),(10,37),(11,71),(12,91),(13,96),(14,122),(15,125),(16,198),(17,364),(18,494),(19,463),(20,353),(21,263),(22,138),(23,205),(24,167),(25,160),(26,106),(27,77),(28,28),(29,25),(30,23),(31,12),(32,3),(33,2),(34,4),(35,6),(36,2),(37,1),(38,3),(40,2),(41,1),(42,2),(44,2),(45,4),(46,2),(47,2),(48,2),(49,9),(50,22),(51,26),(52,15)], 52),
 2025: s([(1,52),(2,69),(3,67),(4,62),(5,78),(6,121),(7,76),(8,92),(9,46),(10,46),(11,40),(12,28),(13,22),(14,42),(15,18),(16,28),(17,33),(18,30),(19,35),(20,25),(21,10),(22,8),(23,4),(24,6),(25,4),(26,7),(27,5),(28,4),(29,1),(30,1),(31,2),(32,1),(33,3),(35,3),(36,1),(38,2),(39,3),(40,3),(41,5),(42,1),(43,1),(48,1),(49,2),(50,1),(52,1)], 52),
 2026: s([(1,2),(2,2),(3,3),(4,7),(5,2),(6,4),(7,1),(8,3),(9,2),(10,5),(11,3),(12,8),(13,8),(15,1),(16,4),(17,2),(18,3),(19,2),(20,1),(21,3),(22,1),(25,1),(26,3),(27,3),(28,5)], 52),
}

# ------------------------------------------------- criterio semanal (residencia)
CRIT = []   # doenca, ano_epi, semana, laboratorial, clinico, investigacao
def add_crit(doenca, ano, lab, cli, inv=None, n=53):
    L, C = s(lab, n), s(cli, n)
    I = s(inv or [], n)
    for k in range(n):
        if L[k] or C[k] or I[k]:
            CRIT.append([doenca, ano, k + 1, L[k], C[k], I[k]])

add_crit("dengue", 2023,
 [(1,2),(2,1),(3,2),(4,1),(5,1),(6,4),(7,5),(8,1),(9,8),(10,4),(11,9),(12,16),(13,6),(14,12),(15,5),(16,6),(17,4),(18,8),(19,9),(20,9),(21,2),(22,7),(23,2),(24,4),(25,2),(26,1),(29,1),(30,4),(31,1),(32,5),(34,1),(35,1),(36,1),(37,1),(40,2),(43,1),(44,1),(45,1),(49,1),(50,1)],
 [(1,6),(2,5),(3,2),(4,6),(5,11),(6,15),(7,16),(8,17),(9,25),(10,23),(11,32),(12,26),(13,44),(14,30),(15,47),(16,29),(17,23),(18,16),(19,34),(20,10),(21,19),(22,6),(23,3),(24,3),(25,6),(28,1),(29,2),(31,3),(33,2),(36,1),(37,3),(38,1),(39,1),(46,1)])
add_crit("dengue", 2024,
 [(2,2),(3,2),(4,2),(6,1),(7,3),(8,2),(9,2),(10,6),(11,3),(12,2),(13,9),(14,8),(15,7),(16,13),(17,24),(18,39),(19,28),(20,38),(21,27),(22,15),(23,22),(24,13),(25,16),(26,12),(28,1),(30,1),(31,1),(33,1),(35,1),(41,2),(43,2),(47,1),(48,4),(49,5),(50,16),(51,11),(52,5)],
 [(1,1),(2,5),(4,3),(5,1),(6,1),(7,8),(8,7),(9,10),(10,9),(11,19),(12,29),(13,48),(14,67),(15,53),(16,112),(17,88),(18,332),(19,384),(20,248),(21,199),(22,106),(23,153),(24,117),(25,127),(26,82),(27,72),(28,24),(29,23),(30,21),(31,16),(32,3),(33,1),(34,3),(35,10),(36,3),(38,2),(39,2),(40,1),(41,2),(42,2),(43,1),(44,3),(45,4),(46,4),(47,3),(48,2),(49,9),(50,22),(51,36),(52,35)],
 [(16,1)])
add_crit("dengue", 2025,
 [(1,16),(2,21),(3,19),(4,20),(5,12),(6,26),(7,24),(8,20),(9,15),(10,5),(11,9),(12,6),(13,4),(14,2),(15,3),(16,5),(17,1),(18,3),(19,2),(20,2),(21,1),(22,1),(23,1),(25,1),(26,2),(27,2),(28,2),(33,1),(34,2),(35,1),(36,1),(37,1),(39,1),(40,1),(41,2),(42,1),(43,1),(45,1),(46,1),(49,1),(53,1)],
 [(1,79),(2,87),(3,90),(4,84),(5,104),(6,121),(7,103),(8,106),(9,70),(10,66),(11,67),(12,57),(13,53),(14,52),(15,42),(16,54),(17,53),(18,51),(19,65),(20,34),(21,21),(22,10),(23,10),(24,6),(25,7),(26,10),(27,6),(28,4),(29,4),(30,1),(31,4),(32,1),(33,7),(34,2),(35,2),(36,4),(37,4),(38,7),(39,6),(40,5),(41,8),(42,4),(43,4),(44,4),(45,5),(46,3),(47,2),(48,5),(49,7),(50,5),(51,2),(52,1),(53,3)],
 [(50,1)])
add_crit("chikungunya", 2023, [(12,1),(21,1)], [], n=52)
add_crit("chikungunya", 2024,
 [(6,1),(7,3),(8,8),(9,15),(10,21),(11,14),(12,23),(13,24),(14,21),(15,18),(16,77),(17,91),(18,129),(19,95),(20,103),(21,65),(22,35),(23,52),(24,31),(25,33),(26,21),(27,10),(28,6),(29,1),(33,1),(35,1),(36,2),(44,1),(45,1),(46,1),(48,1),(49,5),(50,4),(51,6),(52,2)],
 [(1,1),(3,1),(6,2),(7,2),(8,3),(9,6),(10,16),(11,57),(12,68),(13,72),(14,101),(15,107),(16,121),(17,273),(18,365),(19,368),(20,250),(21,198),(22,103),(23,153),(24,136),(25,127),(26,85),(27,67),(28,22),(29,24),(30,23),(31,12),(32,3),(33,1),(34,4),(35,5),(37,1),(38,3),(40,2),(41,1),(42,2),(44,1),(45,3),(46,1),(47,2),(48,1),(49,4),(50,18),(51,20),(52,13)], n=52)
add_crit("chikungunya", 2025,
 [(1,6),(2,9),(3,11),(4,8),(5,7),(6,11),(7,7),(8,12),(9,4),(10,4),(11,5),(12,4),(13,2),(15,2),(17,1),(20,1),(21,5),(22,3),(25,1),(26,2),(27,1),(28,1),(31,1),(33,2),(36,1),(39,1),(40,2),(41,2)],
 [(1,46),(2,60),(3,56),(4,54),(5,71),(6,110),(7,69),(8,80),(9,42),(10,42),(11,35),(12,24),(13,20),(14,42),(15,16),(16,28),(17,32),(18,30),(19,35),(20,24),(21,5),(22,5),(23,4),(24,6),(25,3),(26,5),(27,4),(28,3),(29,1),(30,1),(31,1),(32,1),(33,1),(35,3),(38,2),(39,2),(40,1),(41,3),(42,1),(43,1),(48,1),(49,2),(52,1)],
 [(50,1)], n=52)

# ------------------------------------------------------------- tabelas anuais
ANOS_A = [2013,2014,2015,2016,2017,2018,2019,2020,2021,2022,2023,2024,2025,2026]
CRIT_ANO_DEN = {"Laboratorial":[0,11,12,2,8,14,41,412,84,48,153,355,232,17],
                "Clinico-epidemiologico":[2,57,62,22,51,22,35,506,49,26,471,2539,1584,293],
                "Em investigacao":[0,0,0,0,0,0,0,0,0,2,0,1,1,31]}
ANOS_C = [2017,2018,2019,2020,2021,2022,2023,2024,2025,2026]
CRIT_ANO_CHI = {"Laboratorial":[5,11,3,2,3,0,2,922,116,10],
                "Clinico-epidemiologico":[6,2,1,1,0,0,0,2864,957,57],
                "Em investigacao":[0,1,0,0,0,2,0,0,1,12]}
SOROTIPO = {"Ign/Branco":[2,68,73,24,58,36,76,918,133,76,622,2894,1816,340],
            "DEN 1":[0,0,1,0,1,0,0,0,0,0,2,0,0,0],
            "DEN 2":[0,0,0,0,0,0,0,0,0,0,0,1,1,0],
            "DEN 3":[0,0,0,0,0,0,0,0,0,0,0,0,0,1]}
AUTOCTONE = {"Em Branco":[0,5,11,1,11,12,35,9,0,1,24,27,11,3],
             "Sim":[2,47,63,22,48,21,39,906,132,73,593,2858,1790,337],
             "Nao":[0,0,0,0,0,0,2,3,1,2,7,5,13,1],
             "Indeterminado":[0,16,0,1,0,3,0,0,0,0,0,5,3,0]}
EVOL = [["dengue",2023,0,624,0,0],["dengue",2024,1,2894,0,0],
        ["dengue",2025,1,1814,2,0],["dengue",2026,0,3,0,0],
        ["chikungunya",2023,0,2,0,0],["chikungunya",2024,0,3785,1,0],
        ["chikungunya",2025,19,1054,0,1]]
POP = [[2022,89681,"Censo IBGE 2022"],[2023,90371,"interpolacao geometrica 0,769% a.a."],
       [2024,91066,"interpolacao geometrica 0,769% a.a."],
       [2025,91767,"Estimativa IBGE 2025"],[2026,92473,"extrapolacao geometrica 0,769% a.a."]]

# ====================================================================== estilos
NEG = Font(name=FONTE, bold=True, size=10)
REG = Font(name=FONTE, size=10)
CAB = PatternFill("solid", fgColor="D9D9D9")
TOT = PatternFill("solid", fgColor="F2F2F2")
BOX = Border(*[Side(style="thin", color="BFBFBF")] * 4)


def escreve(ws, cab, linhas, larguras=None, congela="A2"):
    ws.append(cab)
    for c in ws[1]:
        c.font, c.fill, c.border = NEG, CAB, BOX
        c.alignment = Alignment(horizontal="center", vertical="center", wrap_text=True)
    for ln in linhas:
        ws.append(ln)
    for row in ws.iter_rows(min_row=2):
        for c in row:
            c.font, c.border = REG, BOX
    ws.freeze_panes = congela
    for i, w in enumerate(larguras or [], start=1):
        ws.column_dimensions[get_column_letter(i)].width = w


wb = Workbook()

# ---------------------------------------------------------------- LEIA-ME
ws = wb.active
ws.title = "LEIA-ME"
info = [
 ["Dados de arboviroses - Caceres/MT", ""],
 ["", ""],
 ["Municipio", "Caceres - MT (codigo IBGE 510250)"],
 ["Filtro geografico", "Municipio de RESIDENCIA"],
 ["Fonte casos", "Ministerio da Saude/SVSA - SINAN Net, via DATASUS/TabNet"],
 ["Fonte populacao", "IBGE - Censo 2022 e estimativa 2025"],
 ["Data de extracao", "julho de 2026"],
 ["", ""],
 ["Definicao dengue", "Casos provaveis: todas as notificacoes exceto descartadas."],
 ["", "Class. Final = Dengue Classico, Dengue com complicacoes, Febre"],
 ["", "Hemorragica do Dengue, Sindrome do Choque do Dengue, Dengue,"],
 ["", "Dengue com sinais de alarme, Dengue grave."],
 ["Definicao chikungunya", "Class. Final = Chikungunya."],
 ["", ""],
 ["Eixo temporal", "Ano epidemiologico e semana epidemiologica de PRIMEIROS"],
 ["", "SINTOMAS (nao data de notificacao) nas abas semanais."],
 ["", "As abas anuais usam Ano de 1o Sintoma (calendario), motivo pelo"],
 ["", "qual os totais anuais divergem levemente das abas semanais."],
 ["", ""],
 ["ATENCAO 1", "A dengue tem semana 53 em 2020 e 2025; o chikungunya nao."],
 ["", "Converter (ano epi, semana) em data antes de concatenar as series."],
 ["ATENCAO 2", "2020 apresenta artefato de vigilancia: 88% dos casos do ano nas"],
 ["", "semanas 1 a 12, com queda abrupta a partir da SE13 (COVID-19)."],
 ["ATENCAO 3", "Cerca de 80% dos casos foram fechados por criterio clinico-"],
 ["", "epidemiologico. Possivel ma-classificacao entre as duas doencas"],
 ["", "durante a epidemia simultanea de 2024."],
 ["ATENCAO 4", "Campo sorotipo preenchido em 0,1% dos registros: inutilizavel."],
 ["ATENCAO 5", "Dados de 2025 e 2026 sujeitos a revisao pelo Ministerio."],
 ["", ""],
 ["Abas", ""],
 ["dengue_semanal", "Casos provaveis por ano epi. x semana epi., 2014-2026"],
 ["chik_semanal", "Casos por ano epi. x semana epi., 2017-2026"],
 ["criterio_semanal", "Criterio de confirmacao por semana, 2023-2025 (formato longo)"],
 ["criterio_anual", "Criterio de confirmacao por ano, ambas as doencas"],
 ["sorotipo_dengue", "Sorotipo por ano (praticamente todo em branco)"],
 ["autoctone_dengue", "Autoctonia por ano"],
 ["evolucao", "Desfecho (cura, obito) por ano"],
 ["populacao", "Populacao humana por ano"],
 ["serie_modelo", "Janela 2024-2026 em formato longo, pronta para o modelo"],
]
for ln in info:
    ws.append(ln)
ws["A1"].font = Font(name=FONTE, bold=True, size=13)
for row in ws.iter_rows(min_row=3):
    for c in row:
        c.font = REG
for r in [3,4,5,6,7,9,13,15,20,22,24,27,28,31,32,33,34,35,36,37,38,39]:
    ws.cell(row=r, column=1).font = NEG
ws.column_dimensions["A"].width = 22
ws.column_dimensions["B"].width = 78

# ------------------------------------------------------- series semanais (wide)
def aba_semanal(nome, dados, nsem):
    ws = wb.create_sheet(nome)
    cab = ["ano_epidemiologico"] + [f"SE{i:02d}" for i in range(1, nsem + 1)] + ["total"]
    linhas = [[ano] + list(v[:nsem]) for ano, v in sorted(dados.items())]
    escreve(ws, cab, linhas, [20] + [6] * nsem + [9], congela="B2")
    ult = get_column_letter(nsem + 1)
    for r in range(2, len(linhas) + 2):
        c = ws.cell(row=r, column=nsem + 2, value=f"=SUM(B{r}:{ult}{r})")
        c.font, c.fill, c.border = NEG, TOT, BOX
    r = len(linhas) + 2
    ws.cell(row=r, column=1, value="TOTAL").font = NEG
    for col in range(2, nsem + 3):
        L = get_column_letter(col)
        c = ws.cell(row=r, column=col, value=f"=SUM({L}2:{L}{r-1})")
        c.font, c.fill, c.border = NEG, TOT, BOX
    ws.cell(row=r, column=1).fill = TOT
    ws.cell(row=r, column=1).border = BOX

aba_semanal("dengue_semanal", DEN, 53)
aba_semanal("chik_semanal", CHI, 52)

# ------------------------------------------------------- criterio semanal (long)
ws = wb.create_sheet("criterio_semanal")
escreve(ws, ["doenca","ano_epidemiologico","semana_epidemiologica","laboratorial",
             "clinico_epidemiologico","em_investigacao","total"],
        CRIT, [14,20,24,13,22,17,9])
for r in range(2, len(CRIT) + 2):
    c = ws.cell(row=r, column=7, value=f"=SUM(D{r}:F{r})")
    c.font, c.fill, c.border = NEG, TOT, BOX

# ------------------------------------------------------------- tabelas anuais
def aba_anual(nome, anos, dic, rot):
    ws = wb.create_sheet(nome)
    cab = [rot] + [str(a) for a in anos] + ["total"]
    linhas = [[k] + list(v) for k, v in dic.items()]
    escreve(ws, cab, linhas, [26] + [8] * len(anos) + [9])
    ult = get_column_letter(len(anos) + 1)
    for r in range(2, len(linhas) + 2):
        c = ws.cell(row=r, column=len(anos) + 2, value=f"=SUM(B{r}:{ult}{r})")
        c.font, c.fill, c.border = NEG, TOT, BOX
    r = len(linhas) + 2
    ws.cell(row=r, column=1, value="TOTAL").font = NEG
    ws.cell(row=r, column=1).fill = TOT
    ws.cell(row=r, column=1).border = BOX
    for col in range(2, len(anos) + 3):
        L = get_column_letter(col)
        c = ws.cell(row=r, column=col, value=f"=SUM({L}2:{L}{r-1})")
        c.font, c.fill, c.border = NEG, TOT, BOX

aba_anual("criterio_anual_dengue", ANOS_A, CRIT_ANO_DEN, "criterio_confirmacao")
aba_anual("criterio_anual_chik", ANOS_C, CRIT_ANO_CHI, "criterio_confirmacao")
aba_anual("sorotipo_dengue", ANOS_A, SOROTIPO, "sorotipo")
aba_anual("autoctone_dengue", ANOS_A, AUTOCTONE, "caso_autoctone_mun_resid")

ws = wb.create_sheet("evolucao")
escreve(ws, ["doenca","ano","ign_branco","cura","obito_pelo_agravo",
             "obito_outras_causas","total"], EVOL, [14,8,13,10,20,22,9])
for r in range(2, len(EVOL) + 2):
    c = ws.cell(row=r, column=7, value=f"=SUM(C{r}:F{r})")
    c.font, c.fill, c.border = NEG, TOT, BOX

ws = wb.create_sheet("populacao")
escreve(ws, ["ano","populacao","origem"], POP, [8,13,44])

# ------------------------------------------------------- serie do modelo (long)
NS = {2024: 52, 2025: 52, 2026: 29}
mod = []
for ano in [2024, 2025, 2026]:
    for k in range(NS[ano]):
        mod.append([ano, k + 1, (ano - 2024) * 52 + k, DEN[ano][k], CHI[ano][k]])
ws = wb.create_sheet("serie_modelo")
escreve(ws, ["ano_epidemiologico","semana_epidemiologica","t_semanas_desde_2024SE01",
             "dengue","chikungunya"], mod, [20,24,26,10,14])
r = len(mod) + 2
ws.cell(row=r, column=1, value="TOTAL").font = NEG
for col, L in [(4,"D"), (5,"E")]:
    c = ws.cell(row=r, column=col, value=f"=SUM({L}2:{L}{r-1})")
    c.font, c.fill, c.border = NEG, TOT, BOX

wb.save("dados_arboviroses_caceres.xlsx")

# ------------------------------------------------------------------ CSV (git)
def csv_wide(nome, dados, nsem):
    df = pd.DataFrame({a: v[:nsem] for a, v in sorted(dados.items())},
                      index=[f"SE{i:02d}" for i in range(1, nsem + 1)]).T
    df.index.name = "ano_epidemiologico"
    df.to_csv(f"csv/{nome}.csv")

csv_wide("dengue_semanal", DEN, 53)
csv_wide("chik_semanal", CHI, 52)
pd.DataFrame(CRIT, columns=["doenca","ano_epidemiologico","semana_epidemiologica",
    "laboratorial","clinico_epidemiologico","em_investigacao"]).to_csv(
    "csv/criterio_semanal.csv", index=False)
pd.DataFrame(mod, columns=["ano_epidemiologico","semana_epidemiologica",
    "t_semanas_desde_2024SE01","dengue","chikungunya"]).to_csv(
    "csv/serie_modelo.csv", index=False)
for nome, anos, dic in [("criterio_anual_dengue", ANOS_A, CRIT_ANO_DEN),
                        ("criterio_anual_chik", ANOS_C, CRIT_ANO_CHI),
                        ("sorotipo_dengue", ANOS_A, SOROTIPO),
                        ("autoctone_dengue", ANOS_A, AUTOCTONE)]:
    pd.DataFrame(dic, index=anos).T.rename_axis("categoria").to_csv(f"csv/{nome}.csv")
pd.DataFrame(EVOL, columns=["doenca","ano","ign_branco","cura",
    "obito_pelo_agravo","obito_outras_causas"]).to_csv("csv/evolucao.csv", index=False)
pd.DataFrame(POP, columns=["ano","populacao","origem"]).to_csv(
    "csv/populacao.csv", index=False)

print("xlsx e csv gerados")
for a, v in sorted(DEN.items()):
    print(f"  dengue {a}: {sum(v)}")
for a, v in sorted(CHI.items()):
    print(f"  chik   {a}: {sum(v)}")

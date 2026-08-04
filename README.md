# ArboCAC-MT

Modelo SEIR–SEI para a co-circulação de dengue e chikungunya em **Cáceres – MT**.

Dados, código e material de apoio do artigo submetido à revista
*Biomatemática* (IMECC/Unicamp).

Vale lembrar que tanto esse repositório, quanto o banco de dados e os códigos passaram por revisão ortográfica, gramatical, organizacional e de linha de raciocínio feita por IA (IA - Claude, modelo OPUS 5, Esforço = Alto), entretanto, nenhuma IA foi utilizada para produzir códigos, analisar dados ou escrever o artigo!

---

## O problema

Em 2024 Cáceres registrou simultaneamente uma epidemia de dengue (2.861 casos)
e a **primeira epidemia de chikungunya de sua história** (3.770 casos, contra 39
notificados em todo o período de 2017 a 2023). Os picos ocorreram em semanas
epidemiológicas consecutivas — SE 18 para o chikungunya, SE 19 para a dengue.

Essa quase-simultaneidade motiva um modelo em que os dois vírus competem pela
mesma população de vetores.

## O modelo

Dois sistemas **SEIR** no hospedeiro humano acoplados a um sistema **SEI** no
vetor *Aedes aegypti*, compartilhado pelos dois vírus:

- 8 compartimentos humanos (4 por vírus) + 5 vetoriais = 13 equações
- sazonalidade por forçante periódica no recrutamento, **sem** séries climáticas
- **mortalidade diferenciada**: vetores infectados morrem antes dos sadios
- compartimento de expostos no vetor, representando o período de incubação
  extrínseca

Resultados: R₀ de 1,91 (dengue) e 1,69 (chikungunya).

---

## Estrutura do repositório

```
00_visao_geral.ipynb            roteiro metodológico: o que foi feito e por quê
01_dados.ipynb                  montagem e conferência das séries
02_modelo.ipynb                 modelo, calibração, métricas e figuras
simulacao_arbovirose_caceres.py mesmo conteúdo do notebook 02, como script
monta_planilha.py               gera o XLSX e os CSV a partir dos dados brutos

csv/                            dados em formato versionável (fonte da verdade)
dados_arboviroses_caceres.xlsx  os mesmos dados em planilha, 11 abas
figuras/                        figuras em PNG e PDF vetorial

artigo_caceres.tex              manuscrito (esperando a publicação para ser divulgado aqui)
fig2_diagrama.tex               diagrama compartimental em TikZ
referencias.bib                 bibliografia
```

## Como reproduzir

```bash
pip install -r requirements.txt
jupyter lab
```

Comece por `00_visao_geral.ipynb`, que explica as decisões do projeto sem
executar nada. Depois execute **`01_dados.ipynb`** — ele cria a pasta `csv/`, da qual o
notebook seguinte depende. Depois `02_modelo.ipynb`, que gera todas as figuras
do artigo. A calibração leva de um a dois minutos.

A semente do gerador aleatório está fixada, de modo que os resultados são
reproduzíveis.

---

## Dados

**Casos:** Ministério da Saúde/SVSA — Sistema de Informação de Agravos de
Notificação (SINAN Net), via DATASUS/TabNet. Município de **residência**,
código IBGE 510250. Extração em julho de 2026.

- *Dengue:* casos prováveis (todas as notificações exceto descartadas), sob as
  classificações finais Dengue Clássico, Dengue com complicações, Febre
  Hemorrágica do Dengue, Síndrome do Choque do Dengue, Dengue, Dengue com
  sinais de alarme e Dengue grave.
- *Chikungunya:* classificação final Chikungunya.

**População:** IBGE — Censo 2022 (89.681 hab.) e estimativa 2025 (91.767 hab.).
Anos intermediários por interpolação geométrica (0,769 % a.a.).

| Arquivo em `csv/` | Conteúdo |
|---|---|
| `dengue_semanal` | ano × semana epidemiológica, 2014–2026 |
| `chik_semanal` | ano × semana epidemiológica, 2017–2026 |
| `serie_modelo` | janela 2024–2026, formato longo, pronta para o modelo |
| `criterio_semanal` | critério de confirmação por semana, 2023–2025 |
| `criterio_anual_*` | critério de confirmação por ano |
| `sorotipo_dengue` | sorotipo por ano |
| `autoctone_dengue` | autoctonia por ano |
| `evolucao` | desfecho (cura, óbito) por ano |
| `populacao` | população humana por ano |

### Advertências

1. **Eixo temporal.** As séries usam ano e semana epidemiológica de *primeiros
   sintomas*, não data de notificação. As tabelas anuais usam ano-calendário —
   por isso os totais divergem levemente entre os dois formatos (dengue 2024:
   2.861 contra 2.895).
2. **Semana 53.** A dengue registra SE 53 em 2020 e 2025; o chikungunya não.
   Converta `(ano, semana)` em data antes de concatenar as séries.
3. **Ano de 2020.** Artefato de vigilância: 88 % dos casos concentram-se nas
   semanas 1 a 12, com queda abrupta a partir da SE 13, coincidente com o
   início das restrições da pandemia de COVID-19.
4. **Critério de confirmação.** Cerca de 80 % dos casos foram fechados por
   critério clínico-epidemiológico, sem exame laboratorial.
5. **Sorotipo.** Preenchido em 7 de 7.143 registros (0,1 %) — inutilizável.
6. **Revisão.** Dados de 2025 e 2026 ainda sujeitos a revisão pelo Ministério.

---

## Limitações

- Sem estrutura sorotípica: a dengue é modelada como cepa efetiva única, e o
  ano de 2023 fica fora da janela de simulação.
- O modelo subestima a altura dos picos de 2024 em 30 % a 40 %.
- Sem coinfecção vetorial e sem estágio aquático do vetor.
- Mistura homogênea e ausência de estrutura espacial — hipótese que
  superestima o tamanho final das epidemias.
- A escala absoluta da longevidade do vetor é a única escolha sem fonte
  primária direta; apenas a *razão* entre longevidades de infectados e sadios
  está ancorada na literatura.
- Calibração qualitativa, por mínimos quadrados, sem intervalos de confiança.

---

## Citação

@MISC{repositorio,
 author  = {V. E. G. Barelli},
 title   = {{ArboCAC-MT}: dados e c\'odigo do modelo {SEIR--SEI} para
            co-circula\c{c}\~ao de dengue e chikungunya em {C}\'aceres/{MT}},
 year    = {2026},
 howpublished = {Reposit\'orio {GitHub}. Dispon\'ivel em
                 \url{https://github.com/Leprechas/ArbovirusCaceresMT}
                 Acesso em: XX/YY/ZZZZ}
}

ou

BARELLI, Vitor Eduardo Girotto. ArboCAC-MT: dados e código do modelo SEIR–SEI para co-circulação de dengue e chikungunya em Cáceres/MT. [S. l.], 2026. 1 repositório GitHub. Disponível em: https://github.com/Leprechas/ArbovirusCaceresMT. Acesso em: X ago. ZZZZ.

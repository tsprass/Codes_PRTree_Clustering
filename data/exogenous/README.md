# Exogenous Market Predictors (`data/exogenous/`)

The $p = 17$ daily exogenous market series used in Section 5 (May 2024 – May 2026) are **not redistributed** in this repository to respect third-party data providers' terms of service.

> **Note:** Pre-computed model outputs (`results/application_fit.rds`, `results/application_clustering.rds`, and `results/application_risk_stats.csv`) are included in the repository, so scripts `06 - Application - Tables and Numbers.R` and `07 - Application - Figures.R` can be executed directly without downloading these files.

To re-run `05 - Application - Run Analysis.R` from scratch, download the daily historical series covering at least `2024-05-02` to `2026-05-29` from the original providers below and place the 17 CSV files in this directory (`data/exogenous/`) using the expected filenames:

## 1. Market, Equity, FX, Commodity, and ETF Series (15 files)

- **Source:** [Investing.com](https://br.investing.com/) (Brazilian Portuguese locale: UTF-8, comma-delimited, decimal mark `,`, grouping mark `.`, date column `Data` in `dd.mm.yyyy` format, closing price column `Último`).

| Variable name in code | Description | Expected filename |
|---|---|---|
| `Dolar` | USD/BRL exchange rate | `USD_BRL Dados Históricos.csv` |
| `Ibovespa` | Ibovespa (B3 benchmark equity index) | `Dados Históricos - Ibovespa.csv` |
| `IBrX100` | IBrX 100 (Brazil 100 equity index) | `Dados Históricos - Índice Brasil 100.csv` |
| `IMAT` | B3 Basic Materials Index | `Dados Históricos - Índice de Materiais Básicos.csv` |
| `IFNC` | B3 Financials Index | `Dados Históricos - Índice Financeiro.csv` |
| `ICON` | B3 Consumption Index | `Dados Históricos - Índice de Consumo.csv` |
| `UTIL` | B3 Public Utilities Index | `Dados Históricos - Índice Utilidade Pública.csv` |
| `S&P_500` | S&P 500 index | `Dados Históricos - S&P 500.csv` |
| `MSCI Emerging Markets ETF` | iShares MSCI Emerging Markets ETF (`EEM`) | `EEM - Histórico.csv` |
| `TIPS_Bond` | iShares TIPS Bond ETF (`TIP`) | `TIP - Histórico.csv` |
| `Treasury_10Years` | US Treasury 10-Year Note ETF (`UTEN`) | `UTEN - Histórico.csv` |
| `Ouro` | Gold Futures | `Dados Históricos - Ouro Futuros.csv` |
| `Ferro` | Iron Ore Fines 62% Fe CFR Futures | `Dados Históricos - Minério de ferro refinado 62% Fe CFR Futuros.csv` |
| `Petróleo` | Brent Crude Oil Futures | `Dados Históricos - Petróleo Brent Futuros.csv` |
| `Soja` | Chicago Soybean Futures | `Dados Históricos - Soja Chicago Futuros.csv` |

## 2. Brazilian Fixed-Income Indices (2 files)

- **Source:** [ANBIMA](https://www.anbima.com.br/informacoes/ima/ima-sh.asp) — *Índice de Mercado ANBIMA (IMA)* historical series (Latin1 encoding, semicolon-delimited `;`, decimal mark `,`, date column `Data de Referência` in `dd/mm/yyyy` format, index column `Número Índice`).

| Variable name in code | Description | Expected filename |
|---|---|---|
| `IMA-S` | ANBIMA IMA-S (floating-rate Selic government bonds) | `IMAS-HISTORICO(Historico).csv` |
| `IMAB5+` | ANBIMA IMA-B 5+ (inflation-linked IPCA bonds, maturity $\ge 5$ years) | `IMAB5MAIS-HISTORICO(Historico).csv` |

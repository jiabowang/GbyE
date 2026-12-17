# GbyE

**GbyE** is a fast and memory-efficient tool for Genome-Wide Association Study (GWAS) with **gene-by-environment (G×E) interaction** or a **multiple-trait model**.

- Written by **Jiabo Wang**, designed by **Zhiwu Zhang** (Zhengjiang Lab, http://zzlab.net).
- Current release: **v1.1** (update date 2026-12-15).
- Contact: wangjiaboyifeng@163.com

---

## 简介（中文）

**GbyE** 是一款面向 **基因与环境互作（G×E）** 以及 **多性状模型** 的全基因组关联分析（GWAS）软件。其核心特点：

1. 同时考虑**个体间的亲缘相关**与**环境/性状间的相关**；
2. 计算高效——例如，在一台 12 核 Mac Pro 上，处理「100 万个体 × 100 万标记 × 5 个环境」的数据仅需约 10 小时。

当前版本 **1.1** 基于 BLINK 1.5 的输入/输出逻辑做了升级，同时保留 GbyE 原有的 G×E 核心统计语义，并内置纯 CPU（无需 OpenCL）的 Linux 编译路径。

---

## Key features

- **G×E interaction GWAS** and **multiple-trait GWAS** in one tool.
- Simultaneously models relatedness among individuals and correlations among environments/traits.
- **Computationally tractable** on large datasets (millions of individuals × markers × environments).
- Multiple input formats: **PLINK**, **numeric**, **HapMap**, **VCF**, and GbyE's internal **binary**.
- Version **1.1** absorbs the input/output-prefix logic and version reporting from **BLINK 1.5** while preserving the GbyE G×E core.

---

## Repository layout

```
.
├── README.md                   # This file
├── bin/
│   └── gbye.1.1.mac            # Prebuilt macOS (arm64) executable
├── src/
│   ├── main.c                  # Core implementation (Mac/Linux shared)
│   ├── gbye.1.1.mac.c          # macOS build entry (includes main.c)
│   └── gbye.1.1.linux.c        # Self-contained Linux CPU single-file source
├── build/
│   └── build_gbye.1.1.linux.sh # One-command Linux build script
├── R_code/
│   ├── GbyE_Simulation2.R      # Simulate correlated multi-environment phenotypes
│   ├── ind_G_E_Simulation.R    # Individual-level G×E simulation
│   └── Manhattan_g&e.R         # Manhattan / QQ plotting
├── demo_data/                  # Example dataset (gemtData.*)
└── user_manual/                # Legacy user manual (docx / pdf)
```

---

## Installation / build

### macOS

A prebuilt **arm64** executable is provided at `bin/gbye.1.1.mac`. To rebuild from source on macOS (requires the OpenCL framework):

```bash
gcc -O2 -o gbye.1.1.mac src/gbye.1.1.mac.c -lm -framework OpenCL
```

### Linux (CPU, no OpenCL required)

The Linux source is a self-contained single file (`src/gbye.1.1.linux.c`) that disables OpenCL and enables the Linux platform branch. Build with:

```bash
bash build/build_gbye.1.1.linux.sh     # produces bin/gbye.1.1.linux
```

or directly:

```bash
gcc -O2 -o bin/gbye.1.1.linux src/gbye.1.1.linux.c -lm
```

> **Note:** the Linux CPU build runs the single-threaded path. `--parallel 1` (OpenCL/GPU) is not available in this build.

---

## Input formats

Select the input format with one of: `--numeric`, `--plink`, `--hapmap`, `--vcf`, or `--binary`.

| Format | Flag | Required files (same prefix) |
|--------|------|------------------------------|
| Numeric | `--numeric` | `<prefix>.dat` (genotype), `<prefix>.map` (SNP chr pos), `<prefix>.txt` (phenotype) |
| PLINK | `--plink` | `<prefix>.bed`, `<prefix>.bim` (or `.map`), `<prefix>.fam` |
| HapMap | `--hapmap` | `<prefix>.hmp` |
| VCF | `--vcf` | `<prefix>.vcf` |
| Binary | `--binary` | GbyE internal compressed binary (from `--compress`) |

**Numeric format details**

- `<prefix>.dat`: marker-major genotype matrix, values `0/1/2`, one row per marker and one column per individual.
- `<prefix>.map`: three columns `SNP Chromosome Position`.
- `<prefix>.txt`: phenotype table; first column is `taxa`, followed by one column per trait/environment (e.g. `taxa trait_1 trait_2`).

---

## Quick start

```bash
# G×E GWAS with two environments, using numeric input
./gbye.1.1.mac --file demo_data/gemtData --numeric --interaction 2 --gwas --cycle_size 200 --max_loop 10

# GWAS with PLINK input
./gbye.1.1.mac --file demo_data/gemtData --plink --gwas --cycle_size 200 --max_loop 10

# Linux (after building)
./bin/gbye.1.1.linux --file demo_data/gemtData --numeric --interaction 2 --gwas --cycle_size 200 --max_loop 10
```

---

## Command-line options

| Option | Argument | Description | Default |
|--------|----------|-------------|---------|
| `--file` | prefix | Input file prefix | — |
| `--out` | prefix | Output prefix | same as `--file` |
| `--numeric` / `--plink` / `--hapmap` / `--vcf` / `--binary` | — | Input format | — |
| `--gwas` | — | Run GWAS | off |
| `--interaction` | N | Enable G×E model with N environments | off |
| `--trait` | int | Trait/environment column to analyze | 1 |
| `--cycle_size` | int | Number of SNPs per cycle | 1000 |
| `--max_loop` | int | BLINK iteration count | 10 |
| `--cutoff` | float | P-value cutoff | 1.0 |
| `--cov` | int | Include covariates (1 = per-env, 2 = first-env) | off |
| `--parallel` | int | 0 = single thread, 1 = CPU/OpenCL parallel | 0 |
| `--compress` | — | Compress HapMap/VCF into internal binary | off |
| `--recode` | — | Recode genotype | off |
| `--host` / `--device` | int | OpenCL device selection (GPU) | — |

---

## Output

The GWAS result is written to `<out>_GWAS_result.txt` with columns:

```
taxa    chr    pos    maf    p_value
```

For a G×E model with N environments, the marker set is expanded N-fold:

- Additive effects keep the original SNP names.
- Interaction effects are suffixed `_2`, `_3`, …, `_N` (e.g. the second environment block uses `_2`).
- The chromosome field of the k-th environment block is shifted to `chr + 100*(k-1)` so that interaction blocks are distinguishable in the result file.

---

## Simulation

`R_code/GbyE_Simulation2.R` provides `GbyE_Simulation2()` to simulate correlated multi-environment phenotypes for power/FDR evaluation. Example:

```r
source("R_code/GbyE_Simulation2.R")

# GD: data.frame with first column "taxa" and one column per marker
ha2 <- c(0.75, 0.75)              # heritability per environment
rg  <- matrix(c(1, 0.6, 0.6, 1), 2)  # genetic correlation
re  <- matrix(c(1, 0.5, 0.5, 1), 2)  # residual correlation
sim <- GbyE_Simulation2(GD, ha2, rg, re, NE = 2, NQTN = 20, effect_sd = 1)
# sim$Y: phenotype; sim$qtn_pos: simulated QTN positions
```

---

## License

GbyE is distributed under a license valid until **2030-12-31**. For a new or extended license, please contact wangjiaboyifeng@163.com.

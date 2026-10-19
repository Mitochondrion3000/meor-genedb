# Pilot validation - rhamnolipid gene detection models

Candidate reporting floor: 25 bits. Search uses permissive
thresholds so weak background hits stay visible.

## 1. Cross-reactivity: models vs curated seed sets

| model \ target | rhlA | rhlB | rhlC |
|---|---:|---:|---:|
| **rhlA** | 13 | 0 | 0 |
| **rhlB** | 0 | 9 | 0 |
| **rhlC** | 0 | 0 | 5 |

## PAO1 (producer)

proteins searched: **5563**

### rhlA
- hits reported (any score): **9**
- hits above 25 bits: **3**
  - `Q51559|Pseudomonas_aeruginosa` score=476.9 bits, E=6.9e-144
  - `Q51553|Pseudomonas_aeruginosa` score=402.1 bits, E=4.2e-121
  - `Q9HX19|Pseudomonas_aeruginosa` score=30.5 bits, E=6.5e-08

### rhlB
- hits reported (any score): **2**
- hits above 25 bits: **2**
  - `Q9HYD1|Pseudomonas_aeruginosa` score=615.4 bits, E=1.4e-185
  - `Q9HW01|Pseudomonas_aeruginosa` score=42.0 bits, E=1.6e-11

### rhlC
- hits reported (any score): **1**
- hits above 25 bits: **1**
  - `Q9I4K5|Pseudomonas_aeruginosa` score=672.9 bits, E=2.1e-203

## K-12 (non-producer)

proteins searched: **4403**

### rhlA
- hits reported (any score): **0**
- hits above 25 bits: **0**

### rhlB
- hits reported (any score): **1**
- hits above 25 bits: **1**
  - `P17443|Escherichia_coli` score=30.6 bits, E=3.8e-08

### rhlC
- hits reported (any score): **0**
- hits above 25 bits: **0**

## 4. Cutoff calibration (leave-one-out true positives)

| gene | n | LOO TP min (bits) | LOO TP median | best K-12 hit (bits) | margin | suggested cutoff (bits) |
|---|---:|---:|---:|---:|---:|---:|
| rhlA | 13 | 244.4 | 458.2 | 0.0 | +244.4 | 122.2 |
| rhlB | 9 | 246.3 | 473.0 | 30.6 | +215.7 | 138.4 |
| rhlC | 5 | 259.7 | 663.5 | 0.0 | +259.7 | 129.8 |

## 5. Verdict

**PAO1 (producer)**
- rhlA: DETECTED (2 protein(s) above 122 bits) -> `Q51559|Pseudomonas_aeruginosa, Q51553|Pseudomonas_aeruginosa`
- rhlB: DETECTED (1 protein(s) above 138 bits) -> `Q9HYD1|Pseudomonas_aeruginosa`
- rhlC: DETECTED (1 protein(s) above 130 bits) -> `Q9I4K5|Pseudomonas_aeruginosa`

**K-12 (non-producer)**
- rhlA: - (0 protein(s) above 122 bits)
- rhlB: - (0 protein(s) above 138 bits)
- rhlC: - (0 protein(s) above 130 bits)

Suggested cutoffs (bits): rhlA=122.2, rhlB=138.4, rhlC=129.8
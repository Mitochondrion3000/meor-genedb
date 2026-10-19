# Pilot diagnostics - background hits and outliers

## What are the background hits?

- `P17443` [Escherichia coli (strain K12)] UDP-N-acetylglucosamine--N-acetylmuramyl-(pentapeptide) pyrophosphoryl-undecapre (len=355)
- `P77044` [Escherichia coli (strain K12)] 2-hydroxy-6-oxononadienedioate/2-hydroxy-6-oxononatrienedioate hydrolase (EC 3.7 (len=288)
- `P75736` [Escherichia coli (strain K12)] Esterase YbfF (EC 3.1.-.-) (len=254)
- `Q51553` [Pseudomonas aeruginosa (strain ATC] (R)-3-hydroxydecanoyl-ACP:CoA transacylase (EC 2.4.1.-) (3-hydroxyacyl-CoA-acyl  (len=300)
- `Q9HW01` [Pseudomonas aeruginosa (strain ATC] UDP-N-acetylglucosamine--N-acetylmuramyl-(pentapeptide) pyrophosphoryl-undecapre (len=357)
- `P77538` [Escherichia coli (strain K12)] Uncharacterized protein YfhR (len=284)
- `G3XCU7` [Pseudomonas aeruginosa (strain ATC] Probable lipase (len=315)
- `Q9HYD1` [Pseudomonas aeruginosa (strain ATC] Rhamnosyltransferase chain B (len=426)

## Leave-one-out per sequence (bits, ascending)

### rhlA  (n=13)
- `A0ACE3JMD8|Pantoea_ananatis_LMG_5342`    244.4
- `A0A1G9WHN4|Pseudomonas_antarctica`    354.7
- `A0A1H0D616|Pseudomonas_antarctica`    357.7
- `A0A7U7EM12|Zestomonas_carbonaria`    385.0
- `A0ABU2DYS5|Burkholderia_pseudomultivorans`    446.0
- `A0A0H2ZE72|Pseudomonas_aeruginosa`    457.4
- `Q51559|Pseudomonas_aeruginosa`    458.2
- `A0A0B6S9D0|Burkholderia_plantarii`    465.3
- `A0A0H2WDW4|Burkholderia_mallei`    475.7
- `A0ABM8R4M9|Paraburkholderia_nemoris`    487.9
- `A0A6J5A1F2|Paraburkholderia_sediminicola`    488.2
- `A0ABN7LP59|Paraburkholderia_haematera`    488.5
- `A0A9N8N9H9|Paraburkholderia_domus`    491.5

### rhlB  (n=9)
- `A0A5M3X2Y9|Acrocarpospora_macrocephala`    246.3
- `A0ABQ4Q677|Noviherbaspirillum_aridicola`    278.9
- `A0ABM8CAY2|Massilia_varians`    371.0
- `A0A512M7W6|Brevifollis_gellanilyticus`    378.5
- `A0A0H2ZD76|Pseudomonas_aeruginosa`    473.0
- `A0A0H2WDF4|Burkholderia_mallei`    501.0
- `A0A0B6RU44|Burkholderia_plantarii`    508.6
- `A0A512JB62|Methylobacterium_oxalidis`    509.4
- `A0A512J014|Methylobacterium_oxalidis`    528.3

### rhlC  (n=5)
- `A0A0H2WEV1|Burkholderia_mallei`    259.7
- `D2EDQ2|Pseudomonas_aeruginosa`    657.4
- `A0A0H2Z832|Pseudomonas_aeruginosa`    663.5
- `D2EDQ3|Pseudomonas_aeruginosa`    663.5
- `Q9I4K5|Pseudomonas_aeruginosa`    665.5

## Reference-set quality

| gene | weakest member (LOO bits) | confidence |
|---|---:|---|
| rhlA | 244.4 | high |
| rhlB | 246.3 | high |
| rhlC | 259.7 | high |

## Master table

- written: `data\curated\meor_genes.tsv` (27 rows)
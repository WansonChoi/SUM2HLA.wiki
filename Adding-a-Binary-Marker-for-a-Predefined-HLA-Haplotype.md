This section describes how to add a binary marker for a predefined HLA haplotype to the T1DGC reference panel, and how to run SUM2HLA with that marker as a candidate.

In the SUM2HLA paper, we used this procedure for the 8.1 ancestral haplotype (8.1 AH). The 8.1 AH binary marker represents the co-occurrence of four classical HLA alleles on the same chromosome: _HLA-C\*07:01_, _HLA-B\*08:01_, _HLA-DRB1\*03:01_, and _HLA-DQB1\*02:01_. We use the 8.1 AH as the example throughout this page.

The process consists of five main steps:
1. **Extracting phased classical HLA alleles**
2. **Encoding the haplotype as a binary marker**
3. **Adding the marker to the reference panel**
4. **Recalculating the reference matrices**
5. **Running SUM2HLA with the haplotype marker**


## Before You Start

This page continues from [Constructing the T1DGC Reference Correlation Matrix](https://github.com/WansonChoi/SUM2HLA/wiki/Constructing-the-T1DGC-Reference-Correlation-Matrix). You need the following:

- The preprocessed T1DGC genotype from that page: `SUM2HLA.T1DGC_REF.hg19.SNP+HLA.{bed,bim,fam}` (8,205 markers, 5,225 individuals).
- Two files from the original T1DGC download: `T1DGC_REF.bgl.phased` and `T1DGC_REF.fam`.
- Three scripts in the `src/` directory of this repository: `extract_HLA_haplotypes.py`, `summarize_HLA_haplotypes.py`, and `make_HLAh_single_marker.py`. They use only the Python standard library.
- PLINK v1.9.

We need two inputs because a haplotype marker requires phase information. The preprocessed genotype is unphased, so it cannot show which alleles are on the same chromosome. `T1DGC_REF.bgl.phased` contains the phased haplotypes that SNP2HLA uses for HLA imputation. We read the alleles of each chromosome from this file. Then we add the new marker to the preprocessed genotype.


## 1. Extracting Phased Classical HLA Alleles

First, we read the 2-field classical HLA alleles of each chromosome from the phased file:

```bash
python src/extract_HLA_haplotypes.py \
    --bgl T1DGC_REF.bgl.phased \
    --out-prefix HLAhaplotypes.T1DGC \
    --field 2-field
```

In `T1DGC_REF.bgl.phased`, each individual has two phased haplotype columns, and each classical HLA allele is a binary marker with the alleles P (present) and A (absent), for example `HLA_C_0701`. For each chromosome and each of the eight HLA genes (_HLA-A_, _HLA-B_, _HLA-C_, _HLA-DPA1_, _HLA-DPB1_, _HLA-DQA1_, _HLA-DQB1_, and _HLA-DRB1_), the script records the allele whose marker is P.

- If no marker of a gene is P on a chromosome, the script records `NA` for that gene.
- If two or more markers of a gene are P on one chromosome, the script excludes the individual. These individuals are listed in `HLAhaplotypes.T1DGC.2-field.excluded_samples`.

The output `HLAhaplotypes.T1DGC.2-field.tsv` has two rows per individual, one for each chromosome.

Next, we keep only the chromosomes that have an allele call at all eight genes:

```bash
python src/summarize_HLA_haplotypes.py HLAhaplotypes.T1DGC.2-field.tsv
```

This writes `HLAhaplotypes.T1DGC.2-field.complete.tsv`, which is the input of the next step. It also writes `HLAhaplotypes.T1DGC.2-field.complete.frq`, which lists each eight-gene haplotype with its count and frequency.

For the T1DGC reference panel, the first command keeps 5,211 individuals and excludes 14. The second command keeps 10,327 of the 10,422 chromosomes.


## 2. Encoding the Haplotype as a Binary Marker

We then encode the predefined haplotype as one binary marker:

```bash
python src/make_HLAh_single_marker.py \
    --hap-tsv HLAhaplotypes.T1DGC.2-field.complete.tsv \
    --ref-fam T1DGC_REF.fam \
    --alleles "C=07:01,B=08:01,DRB1=03:01,DQB1=02:01" \
    --out HLAh_8.1AH
```

- `--hap-tsv`: The complete chromosomes from Step 1.
- `--ref-fam`: The individuals of the reference panel. The marker genotype is written for these individuals in this order.
- `--alleles`: The constituent alleles of the haplotype, as comma-separated `<gene>=<2-field allele>` pairs. The gene is one of `A`, `B`, `C`, `DPA1`, `DPB1`, `DQA1`, `DQB1`, and `DRB1`.
- `--out`: The output prefix. The script writes `HLAh_8.1AH.{ped,map,a1_allele}`.

The script codes each chromosome as P if it carries all of the specified alleles, and as A otherwise. The dosage of an individual is the number of chromosomes coded as P (0, 1, or 2). Only individuals whose two chromosomes are both in `--hap-tsv` receive a genotype. The other individuals are coded as missing (`0 0`). Because of this rule, the same individuals are genotyped for every haplotype definition.

The marker name is `HLAh_` followed by one `<gene>_<allele>` segment per allele, with the colon removed from the allele. The segments are joined by `+` in the order given in `--alleles`. The 8.1 AH marker is therefore `HLAh_C_0701+B_0801+DRB1_0301+DQB1_0201`. The script places the marker at chr6:31,327,661 (hg19) by default (`--chr`, `--bp`). This position is the midpoint of the panel's marker range (29,494,897 to 33,160,425). It is an assigned value, not the location of a variant.

For the 8.1 AH, the script prints:

```
marker            : HLAh_C_0701+B_0801+DRB1_0301+DQB1_0201
fam individuals   : 5225
genotyped / missing: 5116 / 109
carrier chromosomes: 1161 / 10232  (freq 0.113468)
wrote: HLAh_8.1AH.{map,ped,a1_allele}
```

_Note: The script does not check whether the specified alleles exist in the panel. If the number of carrier chromosomes is 0, check the allele names in `--alleles`._

Finally, we convert the marker into PLINK binary format, with P as the A1 allele:

```bash
plink --make-bed \
    --file HLAh_8.1AH \
    --a1-allele HLAh_8.1AH.a1_allele \
    --out HLAh_8.1AH \
    --allow-no-sex --keep-allele-order
```


## 3. Adding the Marker to the Reference Panel

We merge the new marker into the preprocessed genotype and recalculate the allele frequencies:

```bash
plink --make-bed \
    --bfile SUM2HLA.T1DGC_REF.hg19.SNP+HLA \
    --bmerge HLAh_8.1AH \
    --out SUM2HLA.T1DGC_REF.hg19.SNP+HLA+HLAh \
    --allow-no-sex --keep-allele-order

plink --freq \
    --bfile SUM2HLA.T1DGC_REF.hg19.SNP+HLA+HLAh \
    --out SUM2HLA.T1DGC_REF.hg19.SNP+HLA+HLAh.FRQ \
    --allow-no-sex --keep-allele-order
```

The merged genotype has 8,206 markers (the original 8,205 markers and the 8.1 AH binary marker) and all 5,225 individuals. In the `.bim` file, the new marker appears in position order:

```
6	HLAh_C_0701+B_0801+DRB1_0301+DQB1_0201	0	31327661	P	A
```

Without this line, the `.bim` file is identical to the original `SUM2HLA.T1DGC_REF.hg19.SNP+HLA.bim`. In the `.FRQ.frq` file, the frequency of P is 0.1135 over 10,232 chromosomes.

_Note: During the merge, PLINK warns that some amino acid markers have the same position. These markers are already in the preprocessed genotype, so the warnings are expected._


## 4. Recalculating the Reference Matrices

The two reference matrices must include the new marker. We calculate both matrices again from the merged genotype, using the same procedure as in [§3 of the previous page](https://github.com/WansonChoi/SUM2HLA/wiki/Constructing-the-T1DGC-Reference-Correlation-Matrix#3-correlation-matrix-calculation). The only change is the file prefix.

First, the fine-mapping correlation matrix (`.NoNA.PSD.ld`):

```bash
plink --r square \
    --bfile SUM2HLA.T1DGC_REF.hg19.SNP+HLA+HLAh \
    --out SUM2HLA.CORR.T1DGC_REF.hg19.SNP+HLA+HLAh \
    --allow-no-sex --keep-allele-order
```

```Python
import src.Util as Util

fpath_corr_matrix_raw = "SUM2HLA.CORR.T1DGC_REF.hg19.SNP+HLA+HLAh.ld"
fpath_bim_SNP_HLA     = "SUM2HLA.T1DGC_REF.hg19.SNP+HLA+HLAh.bim"
out                   = "SUM2HLA.T1DGC_REF.hg19.SNP+HLA+HLAh.NoNA.PSD.ld"

Util.wrapper_make_SUM2HLA_LDmatrix(fpath_corr_matrix_raw, fpath_bim_SNP_HLA, out)
```

Then, the EM/haplotype-r² matrix for summary-based clumping (`.EM_haplotype_r2.npy`):

```bash
python src/em_r2.py \
    --bfile SUM2HLA.T1DGC_REF.hg19.SNP+HLA+HLAh \
    --out   SUM2HLA.T1DGC_REF.hg19.SNP+HLA+HLAh.EM_haplotype_r2.npy
```

Both matrices have dimensions 8206 x 8206. We recalculate the whole correlation matrix rather than adding one row and column to the old matrix. The correction to a positive semi-definite matrix uses the eigenvalues of the whole matrix, so adding one marker can also change entries outside the new row and column.


## 5. Running SUM2HLA with the Haplotype Marker

To include the haplotype marker as a candidate, give the new prefix to `--ref` and add `--include-HLAh`:

```bash
python SUM2HLA.py \
    --sumstats <GWAS summary statistics> \
    --ref SUM2HLA.T1DGC_REF.hg19.SNP+HLA+HLAh \
    --out <output prefix> \
    --include-HLAh
```

SUM2HLA reads the four reference files from this prefix: `.bim`, `.FRQ.frq`, `.NoNA.PSD.ld`, and `.EM_haplotype_r2.npy`.

By default, SUM2HLA calculates APPs within three candidate sets. `--include-HLAh` adds three more candidate sets that include the markers whose names start with `HLAh`. Each candidate set produces one output file, `<output prefix>.<candidate set>.APP`. With the 8.1 AH marker, the candidate sets are as follows:

| Candidate set | Markers | Number of candidates |
| :--- | :--- | ---: |
| `AA+HLA` | amino acid positions and classical HLA alleles | 1,474 |
| `HLA` | classical HLA alleles | 298 |
| `AA` | amino acid positions | 1,176 |
| `HLAh` | haplotype marker | 1 |
| `HLA+HLAh` | classical HLA alleles and the haplotype marker | 299 |
| `AA+HLA+HLAh` | amino acid positions, classical HLA alleles, and the haplotype marker | 1,475 |

The first three sets are the default. The last three sets are added by `--include-HLAh`. If you use `--include-HLAh` with a reference panel that has no `HLAh` marker, SUM2HLA stops with an error.

The paper calls this analysis the 8.1 AH-aware version of SUM2HLA. For the 8.1 AH analysis, we used the `HLA+HLAh` set. This set contains the 8.1 AH binary marker and the 298 binary markers for classical HLA alleles, including the four constituent alleles. We used only the APPs of round 1, so we also added `--skip-SWCA`.


## Using Another Haplotype

To add a different haplotype, change `--alleles` and the output prefixes, and repeat Steps 2 to 5. Step 1 does not depend on the haplotype, so you can reuse its output. For example, `--alleles "DRB1=15:01,DQB1=06:02"` creates the marker `HLAh_DRB1_1501+DQB1_0602`. Each run of `make_HLAh_single_marker.py` creates one marker. In the paper, we added only one haplotype marker, the 8.1 AH, which we selected based on prior knowledge.

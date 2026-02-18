This section describes the procedure for generating the Type 1 Diabetes Genetics Consortium (T1DGC) reference LD matrix used in the SUM2HLA paper.

The process consists of three main steps:
1. **Acquiring the T1DGC reference dataset**
2. **Preprocessing**
3. **LD calculation**


## 1. Acquiring the T1DGC Reference Dataset

The T1DGC reference panel dataset can be requested for academic research purposes via the following link: [https://repository.niddk.nih.gov/study/173](https://repository.niddk.nih.gov/study/173). As this dataset contains individual-level data and involves potential privacy issues, you must request and download the data directly through the provided link.

Upon downloading, the dataset consists of the following 6 files:

- `T1DGC_REF.bed`
- `T1DGC_REF.bim`
- `T1DGC_REF.fam`
- `T1DGC_REF.FRQ.frq`
- `T1DGC_REF.bgl.phased`
- `T1DGC_REF.markers`


_(Note: The output prefix "T1DGC_REF" may vary slightly depending on the downloaded version.)_

While these 6 files are originally intended for HLA imputation using **SNP2HLA**, **SUM2HLA** only requires the three PLINK genotype files (`T1DGC_REF.{bed,bim,fam}`) to construct the reference LD matrix.

## 2. Preprocessing

We perform the following key preprocessing steps on the three T1DGC PLINK genotype files (original T1DGC genotype data, hereafter; M=8,961):

- **Liftover:** Convert genomic coordinates from hg18 to hg19.
- **Exclusion:** Remove strand-ambiguous SNPs (i.e., SNPs with A/T or G/C allele pairs).
- **Allele Harmonization:** Unify allele character sets with the bi-allelic SNPs from the 1000 Genomes Project (1kG) open genotype dataset (i.e., resolving strand flips).
- **Allele Matching:** Match the effect and non-effect alleles to those in the 1kG genotype data.

Since we assume all input GWAS summary statistics for SUM2HLA will be in **hg19**, we performed a liftover of all T1DGC genotype markers to hg19 (the distributed T1DGC dataset is in hg18 by default). Subsequently, we excluded all strand-ambiguous SNPs (A/T or G/C pairs) as their effect direction cannot be unambiguously determined.

To harmonize the allele characters and effect/non-effect alleles with the 1kG dataset, we downloaded the chromosome 6 genotype data (`ALL.chr6.shapeit2_integrated_v1a.GRCh38.20181129.phased.vcf.gz`) from the [1000 Genomes Project FTP site](https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000_genomes_project/release/20181203_biallelic_SNV/). Since the 1kG data is in hg38, we also lifted it over to hg19.

We then performed an `inner_join` between the 1kG marker set and the T1DGC marker set based on hg19 positions to determine which SNPs required flipping (i.e., `plink --flip`) and which allele should be set as the effect or non-effect allele (`T1DGC_prepr/EFF_DIREC_PANEL.T1DGC.vs.1kG_30x+dbSNP.txt`). Based on this, we prepared three auxiliary files for preprocessing:

1. `T1DGC_prepr/EFF_DIREC_PANEL.T1DGC.vs.1kG_30x+dbSNP.ToFLIP`: Markers requiring a strand flip.
2. `T1DGC_prepr/EFF_DIREC_PANEL.T1DGC.vs.1kG_30x+dbSNP.a2-allele`: Specifies the non-effect allele for each marker.
3. `T1DGC_prepr/EFF_DIREC_PANEL.T1DGC.vs.1kG_30x+dbSNP.v2_rs17354619.ToExtract`: The subset of markers to extract.


We processed the T1DGC genotype by splitting it into SNP markers and HLA variant markers. First, we flipped the SNPs and matched the effect directions using the following command:

```bash
plink --make-bed \
    --bed T1DGC_REF.bed \
    --bim T1DGC_REF.hg19.bim \
    --fam T1DGC_REF.fam \
    --extract EFF_DIREC_PANEL.T1DGC.vs.1kG_30x+dbSNP.v2_rs17354619.ToExtract \
    --flip EFF_DIREC_PANEL.T1DGC.vs.1kG_30x+dbSNP.ToFLIP \
    --a2-allele EFF_DIREC_PANEL.T1DGC.vs.1kG_30x+dbSNP.a2-allele 2 1 \
    --allow-no-sex \
    --out SUM2HLA.T1DGC_REF.hg19
```

- `--bed`, `--bim`, `--fam`: Input the original T1DGC files.
- `--extract`, `--flip`, `--a2-allele`: Input the auxiliary files prepared for preprocessing.
- In this example, the output prefix is assumed to be `SUM2HLA.T1DGC_REF.hg19`.


Next, we subsetted the HLA variant markers:

```bash
plink --make-bed \
    --bed T1DGC_REF.bed \
    --bim T1DGC_REF.hg19.bim \
    --fam T1DGC_REF.fam \
    --extract REF_T1DGC.hg19.HLA.ToExtract \
    --a1-allele REF_T1DGC.hg19.HLA.a1_allele \
    --out SUM2HLA.T1DGC_REF.hg19.HLA \
    --allow-no-sex --keep-allele-order 
```

We prepared `REF_T1DGC.hg19.HLA.ToExtract` and `REF_T1DGC.hg19.HLA.a1_allele` in the `T1DGC_prepr/` directory of this repository for HLA variant preprocessing. Similar to the SNP subsetting, these files are used to extract only the HLA variants. The output prefix here is assumed to be `SUM2HLA.T1DGC_REF.hg19.HLA`.

Finally, we merged the preprocessed SNP file (`SUM2HLA.T1DGC_REF.hg19.{bed,bim,fam}`) and the HLA variant file (`SUM2HLA.T1DGC_REF.hg19.HLA.{bed,bim,fam}`):

```bash
plink --make-bed \
    --bfile SUM2HLA.T1DGC_REF.hg19 \
    --bmerge SUM2HLA.T1DGC_REF.hg19.HLA \
    --out SUM2HLA.T1DGC_REF.hg19.SNP+HLA \
    --allow-no-sex --keep-allele-order 
```


We also generated the allele frequency information for the merged dataset:

```bash
plink --freq \
    --bfile SUM2HLA.T1DGC_REF.hg19.SNP+HLA \
    --out SUM2HLA.T1DGC_REF.hg19.SNP+HLA.FRQ \
    --allow-no-sex --keep-allele-order 
```

_Note: Throughout these processes, samples were not filtered. We utilized the full N=5,225 samples as provided in the distribution._


## 3. LD Calculation

Using the preprocessed and merged file (`SUM2HLA.T1DGC_REF.hg19.SNP+HLA.{bed,bim,fam}`), we calculated the LD matrix using the following command:

```bash
plink --r square \
    --bfile SUM2HLA.T1DGC_REF.hg19.SNP+HLA \
    --out SUM2HLA.LD.T1DGC_REF.hg19.SNP+HLA \
    --allow-no-sex --keep-allele-order 
```

This command generates an LD matrix (`SUM2HLA.LD.T1DGC_REF.hg19.SNP+HLA.ld`) with dimensions 8205 x 8205. However, this raw LD matrix contains **NA** values in some cells and is not **positive semi-definite (PSD)**.

To address this, we set NA values on the diagonal to `1.0` and off-diagonal NA values to `0.0`. Subsequently, we applied eigenvalue clipping to ensure the matrix is PSD. We have provided the `wrapper_make_SUM2HLA_LDmatrix()` function in `src/Util.py` to handle these corrections.

```Python
import src.Util as Util

fpath_LDmatrix_raw = "SUM2HLA.LD.T1DGC_REF.hg19.SNP+HLA.ld"
fpath_bim_SNP_HLA = "SUM2HLA.T1DGC_REF.hg19.SNP+HLA.bim"
out = "SUM2HLA.LD.T1DGC_REF.hg19.SNP+HLA.NoNA.PSD.ld"

Util.wrapper_make_SUM2HLA_LDmatrix(fpath_LDmatrix_raw, fpath_bim_SNP_HLA, out)
```

The `wrapper_make_SUM2HLA_LDmatrix()` function requires the raw LD matrix file, the bim file of the merged/preprocessed T1DGC genotype, and the desired output filename. Running this function generates a preprocessed LD matrix (e.g., `SUM2HLA.LD.T1DGC_REF.hg19.SNP+HLA.NoNA.PSD.ld`) where NA values are corrected and the matrix is PSD.

This completes the creation of the reference LD matrix, a core input for SUM2HLA.

## Conclusion

Consequently, the following 5 files are prepared for use as SUM2HLA inputs:

- `SUM2HLA.T1DGC_REF.hg19.SNP+HLA.bed`
- `SUM2HLA.T1DGC_REF.hg19.SNP+HLA.bim`
- `SUM2HLA.T1DGC_REF.hg19.SNP+HLA.fam`
- `SUM2HLA.T1DGC_REF.hg19.SNP+HLA.FRQ.frq`
- `SUM2HLA.T1DGC_REF.hg19.SNP+HLA.NoNA.PSD.ld`

You can simply plug the output prefix `SUM2HLA.T1DGC_REF.hg19.SNP+HLA` (or your specific prefix) into the `--ref` argument of SUM2HLA.

To facilitate validation of this process, we have uploaded the bim file of the preprocessed T1DGC genotype data used in the main analysis of our paper: `T1DGC_prepr/SUM2HLA.T1DGC_REF.hg19.SNP+HLA.bim`.
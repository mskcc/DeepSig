# DeepSig
Deep Learning-based Mutational Signature Caller for MSK-IMPACT Data

## Overview
**DeepSig** contains single-base substitution (SBS) mutational signature inference tools intended for 
data sets derived from targeted sequencing (MSK-IMPACT) platforms. 
Models for major cancer types, pre-trained using synthetic data derived from whole-genome seqeuencing (WGS)
mutational catalogs and matched to corresponding MSK-IMPACT data, are used to predict presence of all
reference signatures in a new clinical sample based on estimated precision.

For a single sample or a small cohort derived from MSK-IMPACT, the main workflow comprises extracting signature
scores using a cancer type-specific model, making discrete ternary calls, and estimating exposures 
(number of mutations attributed to each signature).

## Input data
Input data are of the form of catalog matrix:

Sample_ID              | A[C>A]A | A[C>A]C  | A[C>A]G | A[C>A]T | C[C>A]A  
---------------------- | ------- | -------- | ------- | ------- | --------
Tumor_Sample_Barcode_1 |     0   |     3    |    5    |    0    |    0  
Tumor_Sample_Barcode_2 |     2   |     1    |    1    |    2    |    0 
Tumor_Sample_Barcode_3 |     5   |     0    |    0    |    1    |    1 

Column names are the the set of categories to which mutation data from sequencing experiments have been classified 
(`Sample_ID` column name is absent in the actual file). These trinucleotide contexts are the pyrimidine bases 
before and after mutation flanked by upstream and downstream nucleotides (96 in total). Each row corresponding 
to `Tumor_Sample_Barcode` contains non-negative counts of single nucleotide variants (SNVs). 
This trinucleotide matrix can be generated using the utility function [maf2cat3](https://github.com/mskcc/DeepSig/blob/main/R/utilities3.R). 
MAF files can be generated from VCF files using [vcf2maf](https://github.com/mskcc/vcf2maf). 
Note: the output from [maf2cat3] needs to be transposed so that rows contain samples.

`DL.call()` will retain samples below `min.M` as `NA`.

## Main caller
The function

    DL.call(catalog, cancer.type = 'pancancer', model.path = './.DeepSig', platform = 'impact', 
            backend = 'keras', min.attr = 1, ...)

will find the pre-trained model corresponding to `cancer.type` and perform signature fitting and filtering.
The `cancer.type` argument is used to choose among pre-trained models:

Cancer type                    | cancer.type  | OncoTree              | ICGC/PCAWG      | TCGA
-------------------------------| ------------ | --------------------- | --------------- | ------
Bladder cancer                 | bladder      | Bladder/Urinary Tract | Bladder         | BLCA
Breast cancer                  | breast       | Breast                | Breast          | BRCA
Glioma                         | cns          | CNS/Brain             | CNS             | GBM
Colorectal cancer              | colorect     | Bowel                 | Colorectal      | COAD
Esophagogastric cancer         | esophagus    | Esophagus/Stomach     | Esophagus       | ESCA/STAD
Germ cell tumor                | gct          |                       |                 | TGCT
Head and neck cancer           | head_neck    | Head and Neck         | Head            | HNSC
Renal cell carcinoma           | kidney       | Kidney                | Kidney          | KICH/KIRC/KIRP
Liver cancer                   | liver        | Liver                 | Liver           | LIHC
Non-small cell lung cancer     | nsclc        | Lung                  | Lung            | LUAD/LUSC
Ovarian cancer                 | ovary        | Ovary/Fallopian Tube  | Ovary           | OV
Pancreatic cancer              | pancreas     | Pancreas              | Pancreas        | PAAD
Prostate cancer                | prostate     | Prostate              | Prostate        | PRAD
Sarcoma                        | sarcoma      | Soft Tissue           | Bone_SoftTissue | SARC
Small cell lung cancer         | sclc         | CSCLC                  |                 |
Melanoma                       | skin         | Skin                  | Skin            | SKCM
Endometrial cancer             | uterus       | Uterus                | Uterus          | UCEC
Pan-cancer model               | pancancer    |                       |                 |


Input argument `cancer.type` will be checked against the second column above. If it does not match one, it will be 
thought of as an [oncoTree](https://oncotree.mskcc.org/) code, and an attempt will be made to match it to `cancer.type`
using [oncoTree()](https://github.com/mskcc/DeepSig/blob/main/R/oncotree.R). This matching of oncotree code to `cancer.type`
is mostly based on the top-level `tissue` name of oncotree hierarchy, except for germ cell tumor and `sclc`.
OncoTree codes are case-insensitive. For example, `SEM`, `nsgct` and `MGCT`
select the `gct` model and share its managed cache for the requested platform
and version. Select a custom model explicitly with `model.dir`.
If `cancer.type` does not match an oncotree code, it will be thought of as a custom model (see below).
The argument `platform` is either `impact` (default) or `wes`, with the latter based on MSK-WES cohort.

In general, the choice of which model to apply for a cohort should be based on the knowledge of how similar the cohort
is to one of the tissue of origin-based cancer types above. For rare cancer types, cancer of unknown primary, and samples
for which signatures not in the reference might be expected (e.g., lung cancer samples with history of treatment with 
temozolomide or hypermutation with POLE oncogenic mutations), `pancancer` model can be used. The drawback of `pancacer` model is
that detection precision and recall are generally lower than cancer type-specific models.

To reduce the size of package, default models are not included in the package. The `model.path` argument (by default `./.DeepSig`)
is the path where trained models can be found: directory containing SBS* subdirectories, similar
to those in [inst/extdata/dlsig/impact/v1.0/breast](https://github.com/mskcc/DeepSig/tree/main/inst/extdata/dlsig/impact/v1.0/breast),
and other associated files (`refsig.txt` and `threshold_npv.txt`) will be looked for in
`model.path/[platform]/[version]/[cancer.type]` subdirectory (for example,
`.DeepSig/wes/v1.0/gct`). IMPACT and WES downloads have separate caches.
The table of reference signatures (`refsig.txt`) in a model can be looked up from pre-trained model directories (e.g., for breast cancer,
see [inst/extdata/dlsig/impact/v1.0/breast](https://github.com/mskcc/DeepSig/tree/main/inst/extdata/dlsig/impact/v1.0/breast)).
If this main subdirectory does not exist, an attempt will be made to 
download these files to the directory with
[modelFetch()](https://github.com/mskcc/DeepSig/blob/main/R/modelFetch.R).
It lists the model's files with a single [GitHub REST API](https://docs.github.com/en/rest?api=&apiVersion=2022-11-28)
request and downloads them from `raw.githubusercontent.com`, which is not subject to the API rate limit.
Unauthenticated API requests are limited to 60 per hour per IP address, which shared networks can exhaust;
a rate-limit failure reports when it resets. Setting the environment variable `GITHUB_PAT` or `GITHUB_TOKEN`
to a GitHub token authenticates the request and raises the limit.
Each managed cache records its platform, version, cancer type, source URL/path
and model-file checksums in `.deepsig-model.json`. Reuse checks this metadata
and the files. A changed source or damaged cache produces an actionable error.
Downloads are staged and published after completion, so an interrupted download
can be retried without reusing partial files.

For offline use, copy the managed cache with its metadata and retain its
directory layout. Older `model.path/[cancer.type]` caches have no platform
provenance and are not reused automatically. To select an existing custom or
pre-downloaded directory explicitly, use:

```r
DL.call(catalog, platform = 'wes', model.dir = '/path/to/wes/gct')
```

For an unlabelled directory, the caller is responsible for selecting the correct
platform's files. If the selected directory has DeepSig cache metadata, its
platform and checksums are still checked. An explicit directory takes precedence
over automatic model selection. Managed caches can be refreshed by removing
the affected platform/version/model directory or choosing another `model.path`.
The corresponding WES model files are fetched from 
[inst/extdata/dlsig/wes/v1.0/breast](https://github.com/mskcc/DeepSig/tree/main/inst/extdata/dlsig/wes/v1.0/breast).

### Using models placed manually under `model.path`

A directory under `model.path` is only used if it carries the checksum record described above, which
downloads write automatically. For files you placed there yourself (for example, a clone of the model
directories), label them once with `modelRegister()` after checking that the files are the intended ones:

```r
modelRegister('breast', model.path = '/path/to/models', platform = 'impact', version = 'v1.0')
DL.call(catalog, cancer.type = 'breast', model.path = '/path/to/models')
```

or from a shell:

```shell
$ Rscript -e 'library(DeepSig); modelRegister("breast", model.path = "/path/to/models")'
```

Later changes to the files are detected. Use `overwrite = TRUE` to register again after changing them
(adding hidden files such as `.DS_Store` counts as a change). To use a directory without registering it,
pass it as `model.dir`.

### Torch models

Models trained with PyTorch (MLP architecture) can be used with `backend = 'torch'` (currently only for `impact`):

```r
z <- DL.call(catalog, cancer.type = 'breast', backend = 'torch',
             model.path = '/path/to/inst/extdata/dlsig_torch')
```

A torch model directory, `model.path/[platform]/[version]/[cancer.type]`, such as
[inst/extdata/dlsig_torch/impact/v1.0/breast](https://github.com/mskcc/DeepSig/tree/main/inst/extdata/dlsig_torch/impact/v1.0/breast),
has one multi-output model for all signatures instead of one file per signature:

File             | Content
---------------- | -------
`model.pt2`      | Model exported with `torch.export` (`torch.export.save`), mapping 96 counts to one probability per signature
`refsig.txt`     | Reference signatures; the columns must be in the order of the model outputs
`thresholds.tsv` | Tab-separated table with a row of thresholds per signature (see [Output](#output))

Torch scores are probabilities in [0, 1]; the calls and the `threshold` element of the result follow the
`thresholds.tsv` format described in [Output](#output).
Downloading, `model.path` caching, `modelRegister()` and `model.dir` work as for Keras models; the cached files are
`model.pt2`, `refsig.txt` and `thresholds.tsv`. Models are loaded with `torch.export.load`
by [inst/python/predict.py](https://github.com/mskcc/DeepSig/blob/main/inst/python/predict.py), so no model code
or pickled checkpoint is executed.

Notes:
- Use a separate `model.path` for each backend; a directory registered or cached for one backend is rejected by the other
  with an error naming the backend it holds. The default `model.path` is `./.DeepSig` for Keras and `./.DeepSig_torch`
  for torch, so downloaded models of the two backends never share a directory. An explicit `model.path` is used as given.
- TensorFlow and torch cannot be loaded in the same Python process (it can crash), so use one backend per R session.
  `DL.call` stops with an error if the other framework is already loaded.
- On macOS, torch cannot share an R session with `data.table` (including MAF input through `data.table::fread`);
  `DL.call` stops with an error if `data.table` is loaded.

### Regression tests

Run `testthat::test_local()` from the source checkout for model-resolution tests.
These use synthetic catalogs and mock Python inference and model downloads.
The torch backend tests also mock Python inference.
To also compare real TensorFlow inference for `gct`, `SEM`, `nsgct` and `MGCT`,
install the Python dependencies described below, set `DEEPSIG_TEST_INFERENCE=true`
and set `DEEPSIG_TEST_MODEL_PATH` to the absolute path of
`inst/extdata/dlsig/impact/v1.0` in the checkout. This integration test uses the existing
pre-trained models and requires no patient data or model downloads.
The platform-separation test also uses the
`inst/extdata/dlsig/wes/v1.0` models; set `DEEPSIG_TEST_WES_MODEL_PATH` to the absolute path of
that directory. It compares cached predictions with explicitly selected IMPACT
and WES models using the same synthetic catalog.

As an example, the following script will generate outputs for the TCGA-OV samples using `ovary` pre-trained model:

    > library(DeepSig)
    > xcat <- read.table(system.file('extdata', 'tcga_ov_xcat.txt', package = 'DeepSig'), header = TRUE, sep = '\t')
    > z <- DL.call(catalog = t(xcat), cancer.type = 'ovary')
    > names(z)
      [1] "score"        "ternary.call" "exposure"     "ref.sig"      "threshold"


### Output
The return value is a list of 5 data frames as shown in the above example: `score`, `ternary.call`, `exposure`,
`ref.sig` and `threshold`.

#### Scores

The component **score** contains
continuous scores for the presence of each sample-signature combination (real-valued for Keras models, as below;
probabilities in [0, 1] for torch models): 

sid            | M    | SBS1    | SBS2.13  | SBS3     | SBS5    | SBS6  
-------------- | ----:| ------: | -------: | -------: | ------: | -----:
TCGA.61.2092   | 141  | 5.24    | 2.72     | 9.03     | 2.67    | -4195  
TCGA.36.2540   | 10   | 2.93    | -1.39    | 1.57     | 1.57    | -73      
TCGA.24.1467   | 9    | -0.09   | -1.44    | -0.50    | -0.50   | -849 

where the columns show the repertore of reference signatures present in the **ovary** model being used.
The columnn labeled **M** shows the total number of mutations for each sample.

#### Ternary calls

The scores are clipped into discrete calls using the thresholds (see [Thresholds](#thresholds)) as shown in `ternary.call`:

sid            | M    | SBS1    | SBS2.13  | SBS3
-------------- | -----| ------- | -------- | -----------
TCGA.61.2092   | 141  | P       | P        | P
TCGA.36.2540   | 10   | P       | I        | P
TCGA.24.1467   | 9    | I       | N        | I

There are three types of calls:
- `P` (positive): signature is present with minimum precision of 0.9
- `N` (negative): signature is not present with minimum NPV of 0.9
- `I` (indeterminate): signature is neither present with minimum precision of 0.9 nor absent with mininum NPV of 0.9

#### Exposures

The component `exposure` is a data frame of exposure proportions for all signatures with either `P` or `I` calls:

sid            | M    | SBS1    | SBS2.13  | SBS3
-------------- | -----| ------- | -------- | -----------
TCGA.61.2092   | 141  | 0.18    | 0.05     | 0.18
TCGA.36.2540   | 10   | 0.82    | 0        | 0.17
TCGA.24.1467   | 9    | 0.52    | 0        | 0

These proportions are obtained by fitting the subset of signatures with `P` or `I` calls to each catalog using
[extractSig](https://github.com/mskcc/DeepSig/blob/main/R/extract.R), which uses
maximum likelihood estimation.
Additionally, any proportions that lead
to attribution (proportion times `M`) less than `min.attr` parameter to `DL.call` (default 1) are set to zero.

#### Thresholds

The component **threshold** holds the cut-offs applied to the scores. Its format depends on the backend.

##### Keras models

The threshold values accessbile with **threshold** are input data containing two threshold scores for minimum
estimated precision and minimum negative predictive value (NPV), both of 0.9 for most cases, shown in column
**min_value**:

S        | measure    | min_value | threshold | precision | recall | npv    | engine
-------- | ---------- | --------- | --------: | --------: | -----: | -----: | -------
SBS1     | precision  | 0.9       | 1.90      | 0.90      | 0.09   | 0.73   | mlp
SBS1     | npv        | 0.9       | -2.55     | 0.29      | 0.99   | 0.90   | mlp
SBS2.13  | precision  | 0.9       | 1.22      | 0.90      | 0.19   | 0.77   | mlp
SBS2.13  | npv        | 0.9       | -1.43     | 0.38      | 0.85   | 0.90   | mlp
SBS3     | precision  | 0.9       | 0.92      | 0.90      | 0.85   | 0.62   | mlp
SBS3     | npv        | 0.9       | -1.24     | 0.77      | 1.00   | 0.90   | mlp

The columns **precision**, **recall**, and **npv** show the values attained at the thresholds.
The column **engine** is informational only: either `mlp` or `cnn`, the flavor of DL engines that was used
for optimal performance in training. 

##### Torch models (`thresholds.tsv`)

Unlike the long format of Keras models (two rows per signature, one per measure), **threshold** for a torch model
has one row per signature, as in the tab-separated file `thresholds.tsv` in the model directory, for example:

signature | threshold_precision | threshold_npv | min_precision | min_npv | achieved_precision | recall | achieved_npv | specificity
--------- | ------------------: | ------------: | ------------: | ------: | -----------------: | -----: | -----------: | ----------:
SBS1      | 0.654               | 0.223         | 0.9           | 0.9     | 0.900              | 0.679  | 0.929        | 0.000
SBS2.13   | 0.527               | 0.292         | 0.9           | 0.9     | 0.901              | 0.769  | 0.900        | 0.693
SBS4      | 0.864               | 1.000         | 0.9           | 0.9     | 0.901              | 0.944  | 0.999        | 1.000

- `signature` (required): signature name; the values must be the column names of `refsig.txt`, in the same order.
- `threshold_precision` (required): scores above it are called `P`; chosen so that precision is at least `min_precision`.
- `threshold_npv` (required): scores below it are called `N`; chosen so that NPV is at least `min_npv`.
  A value of 1 means that no sample can be called `N` for that signature.
- Other columns (the targets `min_precision` and `min_npv`, the values attained, counts, prevalence, recall,
  specificity, ...) are informational and may be omitted or extended; only the three columns above are used.

Torch scores above `threshold_precision` are called `P`, scores below `threshold_npv` are called `N`, and anything else
is `I` (`P` takes precedence if the thresholds overlap). The `npv` argument of `DL.call()` does not apply.
A signature with no (or more than one) row in the file is called `I` for every sample with a warning.
`DL.call()` and `modelRegister()` check that `refsig.txt` has 96 rows and the same signatures as `thresholds.tsv`.

#### Reference signatures

The `ref.sig` is informational only since it has been used in training the model and refitting:

Mutation types | SBS1  | SBS3  | SBS2.13 | SBS8
-------------- | ----- | ----- | ------- | ----
A[C>A]A        | 0.027 | 0.014 | 0.004   | 0.02
A[C>A]C        | 0.013 | 0.010 | 0.002   | 0.01
A[C>A]G        | 0.004 | 0.002 | 0.001   | 0.003

The reference signatures are primarily based on existing databases of WGS-derived signatures including
[signal](https://signal.mutationalsignatures.com/).


## Standalone script
If you are not interested in interactive usages with more flexibility and functionality, or want to use **DeepSig** 
as a part of a pipeline, use the command-line script [deepsig.R](https://github.com/mskcc/deepsig/blob/master/exec/deepsig.R). 
If you installed **DeepSig** as an R package using `install_github`, find the path via
```Rscript
system.file('exec', 'deepsig.R', package = 'deepsig')
```

If you cloned the repository, the file is located at the `./exec` subdirectory of the github main directory. We denote this package directory path as `PKG_PATH`. The command syntax is
```shell
$ $PKG_PATH/exec/DeepSig.R -h
usage: ./deepsig.R [-h] -i CATALOG -o OUTPUT -c CANCER_TYPE [-q]

Extract mutational signatures using DeepSig algorithm

options:
  -h, --help            show this help message and exit
  -i CATALOG, --input CATALOG
                        input catalog data file
  -o OUTPUT, --output OUTPUT
                        output directory
  -c CANCER_TYPE, --cancer-type CANCER_TYPE
                        use a model for the specified cancer type
  -q, --quiet           Run quietly
```
The arguments `CATALOG`, `CANCER_TYPER`, and `OUTPUT`specify the paths of input catalog data, cancer type, and output directory.


## Installation

Compilation requires GNU Scientific Library [(GSL)](https://www.gnu.org/software/gsl/). In Ubuntu Linux,

    $ sudo apt-get install libgsl-dev
    
On a Mac,

    $ brew install gsl

Also set 
```
PKG_CPPFLAGS = -I/opt/homebrew/Cellar/gsl/2.7.1/include
PKG_LIBS = -L/opt/homebrew/Cellar/gsl/2.7.1/lib -lgsl -lgslcblas
```
in `~/.R/MAKEVARS` on a Mac (check the links to make sure the correct version number is used).

DL-based filtering requires [tensorflow](https://tensorflow.org/install) and [pandas](https://pandas.pydata.org/getting_started.html). In a Mac,
  
    $ python3 -m pip install pandas h5py tensorflow


See the tensorflow install page for further information.

The torch backend instead requires [torch](https://pytorch.org/get-started/locally/) and numpy
in the Python environment used by `reticulate`:

    $ python3 -m pip install torch numpy

TensorFlow is not needed for it, and the two should not be loaded in the same session (see above).

We currently recommend downloading a source tar.gz file and
installing **DeepSig** via

    > install.packages('DeepSig_v1.0.1.tar.gz', repos = NULL, dependencies = TRUE)

which will also install dependencies.

### Catalog matrix generation

The catalog file as input data can be generated from MAF file using [maf2cat3()](https://github.com/mskcc/DeepSig/blob/master/man/maf2cat3.Rd). It requires a reference genome package, either [BSgenome.Hsapiens.UCSC.hg19](https://bioconductor.org/packages/BSgenome.Hsapiens.UCSC.hg19) 
or [BSgenome.Hsapiens.UCSC.hg38](https://bioconductor.org/packages/BSgenome.Hsapiens.UCSC.hg38) installed:

    > library(BSgenome.Hsapiens.UCSC.hg19)
    > maf <- system.file('extdata', 'brca.maf', package = 'DeepSig')
    > x <- maf2cat3(maf = maf, ref.genome = BSgenome.Hsapiens.UCSC.hg19)
    > write.table(x, file = 'brca_catalog.txt', row.names = TRUE, col.names = TRUE, sep = '\t', quote = F)
    
If you do not want to use R-interface, a command-line script is available, assuming that Bsgenome.Hsapiens.UCSC.hg19 package has been installed:

    $ ./maf2cat3.R -h
    usage: ./maf2cat3.R [-h] MAF CATALOG

    Construct mutational catalog from MAF file with Ref_Tri column

    positional arguments:
      MAF         input MAF file
      CATALOG     output catalog file

    optional arguments:
      -h, --help  show this help message and exit

### De novo inference

See the [vignettes](https://html-preview.github.io/?url=https://github.com/mskcc/DeepSig/blob/main/old/denovo.html)

## PREDICTv4.1.1 R package

The PREDICTv4.1.1 R package provides the most up-to-date implementation of the PREDICT breast cancer prognostic tool, recalibrated using contemporary U.S. data to improve accuracy across racial and ethnic groups. Building on earlier versions, PREDICTv4.1.1 integrates a comprehensive set of clinical variables, including demographics, tumor biomarkers, and treatment information, to generate individualized survival predictions.

PREDICTv4.1.1 also enables optional incorporation of Oncotype DX recurrence scores. Our evaluation shows that while recalibration markedly enhances performance for diverse populations, the incremental benefit of adding Oncotype DX is modest, resulting in limited reclassification of chemotherapy benefit. Overall, the package supports clinicians and researchers by delivering more accurate survival prediction and refined, evidence-based guidance for chemotherapy decision-making.

### Installation

``` r
install.packages("devtools")
library(devtools)
install_github("pengpclab/PREDICTv4.1.1")
library(PREDICTv4.1.1)
```

### Example code

``` r
data(toyData)
ancestry <- toyData[1, 'ancestry']
year <- toyData[1, 'year']
age <- toyData[1, 'age']
smoker <- toyData[1, 'smoker']
er <- toyData[1,'er']
pr <- toyData[1, 'pr']
her2 <- toyData[1, 'her2']
ki67 <- toyData[1, 'ki67']
size <- toyData[1, 'size']
grade <- toyData[1, 'grade']
screen <- toyData[1, 'screen']
nodes <- toyData[1, 'nodes']
radio <- toyData[1, 'radio']
heart.gy <- toyData[1, 'heart_gy']
horm <- toyData[1, 'horm']
gen <- toyData[1, 'gen']
traz <- toyData[1, 'traz']
bis <- toyData[1, 'bis']
grs <- toyData[1, 'grs']
censor <- 10
PREDICTv4.1.1(
  year,
  ancestry,
  age,
  screen,
  size,
  grade,
  nodes,
  er,
  her2,
  ki67,
  pr,
  radio,
  heart.gy,
  horm,
  gen,
  traz,
  bis,
  smoker,
  grs,
  censor
)
```

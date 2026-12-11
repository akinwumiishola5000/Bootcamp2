# Egfr

I built this model during the computer-aided drug design bootcamp run by The
Insilico Lab. It predicts pIC50 from the structure of a molecule.

Author: Ishola

## The data

EGFR inhibitors drawn from ChEMBL, via the TeachOpenCADD teaching collection.
After removing rows with missing values and structures RDKit could not read, 5568 compounds
were left. They contain 1919 distinct Murcko scaffolds. The average molecular weight is
444.2 Da and 54.8 per cent of the compounds break none of Lipinski's four rules,
so this is a library of fairly drug-like molecules rather than fragments or natural products.

Source: https://raw.githubusercontent.com/volkamerlab/teachopencadd/master/teachopencadd/talktorials/T002_compound_adme/data/EGFR_compounds.csv

## How I built the model

Each molecule is described by a Morgan fingerprint of radius 2 folded into 2048
bits, calculated with RDKit 2026.09.3. The model is a random forest of 150 trees from
scikit-learn 1.6.1, with a minimum of two samples per leaf. The random seed is 42,
so the numbers below come out the same every time the notebook is run.

I scored the model two ways. The first holds out 20 per cent of the compounds at
random. The second holds out whole scaffolds, which means every compound in the
test set belongs to a chemical series the model never saw during training.

## Results

| Split | R2 | RMSE (log units) |
|---|---|---|
| Random, 20 per cent held out | 0.695 | 0.792 |
| Scaffold, whole series held out | 0.326 | 0.919 |

The second row is the one that answers the question a project actually asks, which is
whether the model can predict chemistry it has not seen. It is the lower of the two and
it is the number I would quote.

As a check I shuffled the labels at random and trained the same model again. It
scored R2 = -0.203, which is what should happen when there is no real pattern left to
find. If that run had scored well it would have meant something was wrong with the split.

![model performance](figures/figure_2_model_performance.png)

## Where the model can be trusted

For every compound in the scaffold-split test set I found its most similar
training compound by Tanimoto similarity and compared that with the size of the
prediction error. The average similarity to the nearest training compound is 0.655.
The average error by band was 0.89, 0.81, 0.64 log units, going from the least similar
compounds to the most similar.

A prediction for a molecule that sits far from everything in the training set is
not worth much, however confident the number looks. Anyone using this model should
report that similarity alongside the prediction.

![applicability domain](figures/figure_3_applicability_domain.png)

## What I found

Write your paragraph here, between the triple quotes. Replace this text completely.

## Limitations

The measurements come from many different papers and laboratories, and the same
compound measured twice in two places often differs by half a log unit, so no
model trained on this data can be more accurate than that. The model says nothing
about toxicity, selectivity, solubility or whether a compound can be synthesised, and
it inherits whatever bias is in the data, including the fact that compounds which
failed are rarely published.

## What is in this repository

```
README.md                      this file
notebook.ipynb                 the notebook that produced everything here
data/clean_dataset.csv         the cleaned data with the six descriptors
figures/                       the four figures
model/random_forest.joblib     the trained model
model/metrics.json             every number above, machine readable
requirements.txt               the packages needed to run the notebook
CITATION.cff                   how to cite this work
.zenodo.json                   the metadata Zenodo reads when archiving this
LICENSE                        MIT
```

## Running it again

Open `notebook.ipynb` in Google Colab and run the cells in order. The first cell
installs RDKit and scikit-learn. Nothing else needs to be installed and no data
needs to be downloaded by hand, because the notebook reads the dataset from its
source over the internet.

To use the saved model on your own molecules:

```python
import joblib
from rdkit import Chem
from rdkit.Chem import AllChem

model = joblib.load('model/random_forest.joblib')
generator = AllChem.GetMorganGenerator(radius=2, fpSize=2048)
molecule = Chem.MolFromSmiles('CC(=O)Oc1ccccc1C(=O)O')
fingerprint = generator.GetFingerprintAsNumPy(molecule).reshape(1, -1)
print(model.predict(fingerprint))
```

## Citation and licence

If you use this work, please cite it using the details in `CITATION.cff`, or the
Zenodo DOI once the repository has been archived there. The code is released under
the MIT licence. The data keeps the licence of its original source.

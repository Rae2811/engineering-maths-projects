# Handwriting Classification and Denoising

As part of Data Science module at the start of Y2.

To test how well standard classifiers cope when conditions change: the models are trained on my usual handwriting but tested on writing from my non-dominant hand. I also wanted to see whether denoising with PCA and ridge regression could recover the lost accuracy.

Individual coursework (2026). I collected 600 handwritten images of "8" and "S", compared three classifiers using 5-fold cross-validation, and tested on a held-out set written with my non-dominant hand.

- `DataScience.ipynb`: full analysis and write-up
- `pictures.npz`: the 28x28 dataset (train / test / shift splits)
- `results.svg`, `errors.svg`: result plots

Results: 
Accuracy on the shifted (non-dominant hand) set fell to 57-84% depending on the model. Denoising with PCA and ridge regression cut pixel error from about 3030 to about 300.

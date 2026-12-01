"""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""
                             
                             Computer Code Corresponding to:

      Fast Bayesian Analysis of Mixture of Gaussian Structural Equation Models       

                by Khue-Dung Dang, Luca Maestrini and Francis K. C. Hui

                                Last changed: 1 DEC 2026.

"""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""

   The R script SEMfit.R fits SEMMIX and the mixture of latent variables SEM. Data is 
generated according to the numerical study in the paper. 
   
   The file also include code use bootstrap to compute credible intervals for the 
parameters and to compute VDIC and VWAIC
   
   The script examples is supported by files containing functions. These files are 
summarised in the following table. 


---------------------------------------------------------------------------------------
          file name                               description 
---------------------------------------------------------------------------------------

functions_ms.r                        R functions for fitting the model via MFVB.

mixOutcome_covariate_wMissing.stan    Stan function for fitting the model via MCMC.

examples.R                            Main R script for fitting SEMMIX via MFVB and MCMC, 
                                      performing bootstrap and compute VDIC and VWAIC.

---------------------------------------------------------------------------------------


                                     ---o---O---o---

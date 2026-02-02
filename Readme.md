This folder contains the code for the analysis and modelling of the data in the paper "..." by 
Griffin et al. 

The mathematical model is inside the modelling folder. 

It is made of 3 R codes and one .stan program. 

The first code in R is "data_imputation.R", for  data imputation.
This code sources a small helper code named "data_imputation_helper.R" with useful functions for data imputation.

The second code in R is "stan_model_run.R", which runs the network-based model in stan and gets the PAF

This is acompanied by the stan model "stan_model_adjusted.stan"

The third code in R, which is independent from the second, is called "PAF_simpleimputation.R", and it calculates PAF without using network information, but assuming that each partner has the same probability of transmitting to the index



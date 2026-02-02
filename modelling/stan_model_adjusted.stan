data {
  int<lower=1> categories; 

  int<lower=0> num_neg_neg_ind_row; // rows that contribute exp(-Lambda)
  int<lower=0> num_neg_pos_ind_row;
  int<lower=0> num_pos_neg_row;     // rows that contribute 1 - exp(-Lambda)
  int<lower=0> num_pos_pos_row;

  matrix[num_neg_neg_ind_row, categories] neg_partners_neg_ind; 
  matrix[num_neg_pos_ind_row, categories] neg_partners_pos_ind; 
  matrix[num_pos_neg_row, categories] pos_partners_neg_indices; 
  matrix[num_pos_pos_row, categories] pos_partners_pos_indices; 
}

parameters {
  // gamma_j = log(factor_j) for j = 1..categories
  vector[categories] gamma;
}

transformed parameters {
  vector[categories] param_vector = gamma; // alias for clarity
}

model {
  //  priors on log-scale 
  gamma ~ normal(0, 1.5);

  // --- negative-partner groups: contribution exp(-Lambda) => log-likelihood = -Lambda ---
  if (num_neg_neg_ind_row > 0) {
    vector[num_neg_neg_ind_row] eta1 = neg_partners_neg_ind * param_vector;
    // -Lambda = -exp(eta1)
    for (i in 1:num_neg_neg_ind_row)
      target += - exp(eta1[i]);
  }

  if (num_neg_pos_ind_row > 0) {
    vector[num_neg_pos_ind_row] eta2 = neg_partners_pos_ind * param_vector;
    for (i in 1:num_neg_pos_ind_row)
      target += - exp(eta2[i]);
  }

  // --- positive-partner groups: contribution (1 - exp(-Lambda)) => log-likelihood = log(1-exp(-Lambda)) ---
  if (num_pos_neg_row > 0) {
    vector[num_pos_neg_row] eta3 = pos_partners_neg_indices * param_vector;
    for (i in 1:num_pos_neg_row) {
      real a = exp(eta3[i]);                 // Lambda = exp( sum_j x_ij * gamma_j )
      if (a > 50) target += 0;               // log(1 - exp(-a)) ≈ 0 for large a
      else        target += log1m_exp(-a);   // stable computation
    }
  }

  if (num_pos_pos_row > 0) {
    vector[num_pos_pos_row] eta4 = pos_partners_pos_indices * param_vector;
    for (i in 1:num_pos_pos_row) {
      real a = exp(eta4[i]);
      if (a > 50) target += 0;
      else        target += log1m_exp(-a);
    }
  }
}

generated quantities {
  vector[categories] factor = exp(gamma); // original-scale factors: pi, beta_age, beta_N, beta_F
}

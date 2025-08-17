//STAN code for model using Gneiting's non-separable kernel function

functions {
// H nxn -> to nxn length vector
// U mxm -> to mxm length vector
matrix spacetime_nonsep_kernel(real[] H, real[] U, int[,] H_ind, int[,] U_ind, 
                               real sigma2, real beta, real alpha, 
                               real gamma, real a, real c, real delta, int n, int m){
  
  real denom;
  
  matrix[n*m,n*m] K; //check dimensions
  for(i in 1:((n*m)-1)){ //i starts at 1
    K[i,i] = sigma2 + delta; // add delta to diagonal to ensure positive definiteness
    for(j in (i+1):(n*m)){ //j starts at 2
      real h; // realization from H
      real u; // realization from U
      
      int h_ind;
      int u_ind;
      h_ind = H_ind[i,j]; // index from H_ind
      u_ind = U_ind[i,j]; // index from U_ind
      
      h = H[h_ind];
      u = U[u_ind];
      denom = a * pow(abs(u),(2*alpha))+1;
      K[i, j] = sigma2/pow(denom,(beta/2)) * exp(- c * pow(abs(h),2*gamma)/pow(denom,(beta*gamma)));
      K[j, i] = K[i, j]; //since symmetric 
    }
  }
  K[n*m, n*m] = sigma2 + delta; // add delta to diagonal to ensure positive definiteness
  
  return K;
}
}


data {
  int<lower=1> N;      // number of time points
  int<lower=1> D;      // number of units
  int<lower=1> n_k_f;  // number of latent functions for f
  vector[N] time_points; // time points (e.g., 1, 2, ..., N)
  
  real y[N * D];     // target variable (observations)
  int num_treated;           // number of treated units
  int control_idx[N * D - num_treated];   // indices for control units
  
  // Spatial part
  real H[D * D];       // Precomputed distance matrix for counties as a long vector
  int H_ind[D*N, D*N];     // Matrix of indices for accessing H
  //Temporal part
  real U[N*N]; // distance matrix for time points as a long vector
  int U_ind[D*N, D*N]; //matrix of indices for U
}

transformed data {
  real sigma_intercept = 0.1;
  real delta = 1e-9; //small small positive term added to the diagonal of the covariance matrix in order to ensure that our covariance matrix remains positive definite.
}

parameters {
  
  real<lower=0> lengthscale_time;   // lengthscale for temporal kernel
  real<lower=0> lengthscale_space;  // lengthscale for spatial kernel
  real<lower=0> sigma_global;       // scale of global kernel
  real<lower=0> beta;               // exponent parameter in Gneiting's kernel
  real<lower=0,upper=1> alpha; //temporal smoothness
  real<lower=0,upper=1> gamma; //spatial smoothness
  row_vector[D] state_offset;       // offset for each unit
  real<lower=0> sigma_obs;   // standard deviation of observation noise

  real intercept;
  vector[N * D] f_vec;                 // latent function values for GP
}

transformed parameters {
  matrix[N * D, N * D] K_global;
  matrix[N * D, N * D] L_global;
  matrix[D,N] f_mat;

  // Use Gneiting's non-separable kernel to compute the covariance matrix
  K_global = spacetime_nonsep_kernel(to_array_1d(H), U, H_ind, U_ind, sigma_global, beta,
                                      alpha, gamma, lengthscale_time, lengthscale_space, delta, D, N);

  //L_global = cholesky_decompose(add_diag(K_global, rep_vector(1e-9, N * D)));
  f_mat = to_matrix(f_vec, D,N);
}

model {
  
  // Priors
  lengthscale_time ~ inv_gamma(5,5);
  lengthscale_space ~ inv_gamma(5,5);
  
  sigma_global ~ std_normal();
  sigma_obs ~ normal(0, 1);

  beta ~ normal(0.5,0.1);   // Prior for beta in Gneiting's kernel
  
  state_offset ~ std_normal();

  
  //f_vec ~ multi_normal_cholesky(rep_vector(0, N * D), L_global);
  f_vec ~ multi_normal(rep_vector(0, N * D), K_global);
  
  
  y[control_idx] ~ normal(intercept + f_vec[control_idx], sigma_obs);

}

generated quantities {
  
  matrix[N, D] f_samples;   // Posterior predictive samples for latent function f
  vector[N * D] log_lik;    // Log-likelihood for each observation
  matrix[N, D] f_draw;
  real<lower=0> export_sigma_global = sigma_global;
  real<lower=0> export_beta = beta;
  real<lower=0, upper=1> export_alpha = alpha;
  real<lower=0, upper=1> export_gamma = gamma;
  real<lower=0> export_lengthscale_time = lengthscale_time;
  real<lower=0> export_lengthscale_space = lengthscale_space;
  
    for (d in 1:D) {
  for (n in 1:N) {
    int idx = (d - 1) * N + n;
    f_samples[n, d] = normal_rng(intercept + f_vec[idx], sigma_obs);
    //log_lik[idx] = normal_lpdf(y[idx] | intercept + f_vec[idx], sigma_obs);
    }
  }

    
    // Export the latent GP (reconstructed from f_vec)
    f_draw = to_matrix(f_vec, D, N)';  // transpose to get N x D layout
    //for (n in 1:N) {
    //  for (d in 1:D) {
    //    int idx = (n - 1) * D + d;
     //   log_lik[idx] = poisson_log_lpmf(y[idx] | intercept  + f_vec[idx]);
     // }
    //}
}


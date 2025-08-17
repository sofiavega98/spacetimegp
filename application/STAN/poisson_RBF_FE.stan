functions {
  // Custom Kronecker product function
matrix kronecker_product(matrix A, matrix B) {
  matrix[rows(A) * rows(B), cols(A) * cols(B)] C;
  int m;
  int n;
  int p;
  int q;
  m = rows(A);
  n = cols(A);
  p = rows(B);
  q = cols(B);
  
  for (i in 1:m) {
    for (j in 1:n) {
      int row_start;
      int row_end;
      int col_start;
      int col_end;
      
      // Correctly define row and column ranges
      row_start = (i - 1) * p + 1;
      row_end = (i - 1) * p + p;
      col_start = (j - 1) * q + 1;
      col_end = (j - 1) * q + q; // Fix: col_end should be (j - 1) * q + q
      
      // Assign submatrix
      C[row_start:row_end, col_start:col_end] = A[i, j] * B;
    }
  }
  
  return C;
}
}

data {
  int<lower=1> N;      // number of time points
  int<lower=1> D;      // number of units
  int<lower=1> n_k_f;  // number of latent functions for f
  vector[N] time_points; // time points (e.g., 1, 2, ..., N)
  //vector[D] x_coords;  // x-coordinates for spatial units (e.g., longitude)
  //vector[D] y_coords;  // y-coordinates for spatial units (e.g., latitude)
  
  
 
  int<lower=0> y[N * D];     // target variable (observations)
  int num_treated;           // number of treated units
  int control_idx[N * D - num_treated];   // indices for control units
  real<lower=0> offs[N * D]; //offset (population size)
  
  // Spatial part
  real H[D * D];       // Precomputed distance matrix for counties as a long vector
  int H_ind[D*N, D*N];     // Matrix of indices for accessing H
  matrix[D,D] distance_matrix;       // Precomputed distance matrix for counties 
  int<lower=1,upper=D> unit_idx[N*D]; // NEW
}

transformed data {
  real sigma_intercept = 0.1;
}

parameters {
  real<lower=0> lengthscale_time;   // lengthscale for temporal kernel
  real<lower=0> lengthscale_space;  // lengthscale for spatial kernel
  real<lower=0> sigma_global;       // scale of global kernel
  //vector[N*D] z_global;               // latent variable for global GP
  row_vector[D] state_offset;       // offset for each unit

  real<lower=0> sigma_f;            // scale of f kernel
  //matrix[N*D, n_k_f] z_f;             // latent variables for f GP
  //matrix[n_k_f, D] k_f;             // latent function weights for f GP

  real intercept;
  vector[N * D] f_vec;                 // latent function values for GP
  vector[D] county_offset;       // NEW: one offset per county
}

transformed parameters {
  matrix[N * D, N * D] K_global;
  matrix[N * D, N * D] L_global;
    
  // Covariance matrices using squared exponential kernels
  
  // Temporal kernel: squared exponential based on time points
  real time_points_vec[N] = to_array_1d(time_points);
  matrix[N, N] K_time = gp_exp_quad_cov(time_points_vec, sigma_global, lengthscale_time);

  // Spatial kernel: squared exponential based on Euclidean distances between county centroids (x and y coordinates)
  matrix[D, D] K_space;

  K_space=sigma_global^2*exp((-.5 * distance_matrix) / square(lengthscale_space));
  
  
  
  
}

model {
  
  // Priors
  lengthscale_space ~ normal(300, 100);  // GP smoothness over ~300 miles
  lengthscale_time  ~ normal(10, 5);     // Temporal smoothness over ~10 days
  
  sigma_f ~ std_normal();
  sigma_global ~ std_normal();
  state_offset ~ std_normal();

  // GP prior on latent function f
  //f_vec ~ multi_normal_cholesky(rep_vector(0, N * D), L_global);
  
  
  f_vec ~ multi_normal_prec(rep_vector(0, N * D),kronecker_product(inverse(K_space),inverse(K_time)));

  
  // Likelihood on controls only, *index county via unit_idx[pos]*
  {
    int M = size(control_idx);
    vector[M] eta;
    for (i in 1:M) {
      int pos = control_idx[i];
      eta[i] = intercept
             + county_offset[ unit_idx[pos] ]
             + f_vec[pos]
             + log(offs[pos]);
    }
    y[control_idx] ~ poisson_log(eta);
  }
  

}

generated quantities {
  matrix[N, D] f_samples;  // Posterior predictive samples for latent function f
  vector[N * D] log_lik;   // Log-likelihood for each observation
  matrix[N, D] f_draw;
  real export_sigma_global = sigma_global;
  real export_lengthscale_time = lengthscale_time;
  real export_lengthscale_space = lengthscale_space;
  real mu;
  for (d in 1:D) {
    for (n in 1:N) {
      //int idx = (d - 1) * N + n;
      int pos = (d - 1) * N + n;
      f_draw[n, d] = f_vec[pos];
      //f_samples[n, d] = poisson_log_rng(
      //  intercept
      //  + county_offset[idx]
      //  + f_vec[idx]
      //  + log(offs[idx])
     // );
     mu = intercept
              + county_offset[d]
              + f_vec[pos]
              + log(offs[pos]);
      f_samples[n, d] = poisson_log_rng(mu);
    }
  }
}


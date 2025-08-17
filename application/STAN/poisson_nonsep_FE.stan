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
      
      //h = H[h_ind];
      //u = U[u_ind];
      
      // scale distances
      h = H[h_ind]; 
      u = U[u_ind]; 

      
      
      denom = 1/a * pow(abs(u),(2*alpha))+1;
      K[i, j] = sigma2/pow(denom,(beta/2)) * exp(- 1/c * pow(abs(h),2*gamma)/pow(denom,(beta*gamma)));
      K[j, i] = K[i, j]; //since symmetric 
      
     
      //if(i == 1 && j == 2) {
      //print("h = ", h, ", u = ", u, ", denom = ", denom, ", K[i,j] = ", K[i,j]);
      //}
    }
  }
  K[n*m, n*m] =sigma2 + delta; // add delta to diagonal to ensure positive definiteness
  
  return K;
}

}

data {
  int<lower=1> N;      // number of time points
  int<lower=1> D;      // number of units
  int<lower=1> n_k_f;  // number of latent functions for f
  vector[N] time_points; // time points (e.g., 1, 2, ..., N)
  
  int<lower=0> y[N * D];     // target variable (observations)
  int<lower=0> offs[N*D]; //offset (population size)
  int num_treated;           // number of treated units
  int control_idx[N * D - num_treated];   // indices for control units
  
  // Spatial part
  real H[D * D];       // Precomputed distance matrix for counties as a long vector
  int H_ind[D*N, D*N];     // Matrix of indices for accessing H
  //Temporal part
  real U[N*N]; // distance matrix for time points as a long vector
  int U_ind[D*N, D*N]; //matrix of indices for U
  int<lower=1,upper=D> unit_idx[N*D]; // NEW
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
   vector[D] county_offset;       // NEW: one offset per county
  real intercept;
  vector[N * D] f_vec;                 // latent function values for GP
}

transformed parameters {
  matrix[N * D, N * D] K_global;
  matrix[D, N] f_mat;

  // Compute covariance matrix using Gneiting kernel
  K_global = spacetime_nonsep_kernel(
    to_array_1d(H), U, H_ind, U_ind,
    sigma_global, beta, alpha, gamma,
    lengthscale_time, lengthscale_space, delta, D, N
  );

  // Enforce symmetry (helpful for floating-point stability)
  //K_global = 0.5 * (K_global + K_global');

  // Add final jitter to diagonal for Cholesky stability
  K_global += diag_matrix(rep_vector(1e-6, D * N));
  
  //print("K_global[1:3,1:3] = ", K_global[1:3, 1:3]);

  


  // Debug: check eigenvalues to detect non–positive definiteness
  //{
    //vector[D * N] eigvals = eigenvalues_sym(K_global);
    //if (min(eigvals) <= 0 || is_nan(min(eigvals))) {
     // print("K_global is not PD! min eig = ", min(eigvals));
     // print(" Parameters: ",
      //      "sigma_global=", sigma_global,
       //     ", lengthscale_time=", lengthscale_time,
       //     ", lengthscale_space=", lengthscale_space,
        //    ", beta=", beta,
        //    ", alpha=", alpha,
        //    ", gamma=", gamma);
     // reject("Covariance matrix is not positive definite.");
    //}
 // }

  // Reshape f_vec for later use
  f_mat = to_matrix(f_vec, D, N);
}

model {
  matrix[N * D, N * D] L_global;
  
  // Priors
  //lengthscale_time ~ inv_gamma(5,5);
  //lengthscale_space ~ inv_gamma(5,5);
  lengthscale_space ~ normal(300, 100);  // GP smoothness over ~300 miles
  lengthscale_time  ~ normal(10, 5);     // Temporal smoothness over ~10 days
  
  //rho_t      ~ normal(6, 3);       // e.g. half‐correlation in ~6 time‐steps
  //rho_s      ~ normal(150, 75);    // e.g. half‐correlation in ~150 miles
  sigma_global     ~ normal(0, 1);
  beta       ~ beta(1, 1);
  alpha      ~ beta(1, 1);
  gamma      ~ beta(1, 1);
  intercept  ~ normal(0, 1);


  
  //f_vec ~ multi_normal_cholesky(rep_vector(0, N * D), L_global);
  L_global = cholesky_decompose(K_global);
  f_vec ~ multi_normal_cholesky(rep_vector(0, N * D), L_global);

 // GP prior via Cholesky
  //f_vec ~ multi_normal_cholesky(rep_vector(0, N * D), L);

  // Likelihood on control units only
 // y[control_idx] ~ poisson_log(rep_vector(intercept, size(control_idx)) +
  //                              to_vector(county_offset[control_idx]) +
  //                              to_vector(f_vec[control_idx])+
  //                              to_vector(log(offs[control_idx])));
  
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
  
  matrix[N, D] f_samples;   // Posterior predictive samples for latent function f
  vector[N * D] log_lik;    // Log-likelihood for each observation
  matrix[N, D] f_draw;
  real<lower=0> export_sigma_global = sigma_global;
  real<lower=0> export_beta = beta;
  real<lower=0, upper=1> export_alpha = alpha;
  real<lower=0, upper=1> export_gamma = gamma;
  real<lower=0> export_lengthscale_time = lengthscale_time;
  real<lower=0> export_lengthscale_space = lengthscale_space;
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


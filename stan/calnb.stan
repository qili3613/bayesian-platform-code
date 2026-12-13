data {
  int<lower=1> N;
  int<lower=1> M;
  int<lower=1> P;
  int<lower=1> S;
  matrix[N, P] Xp;
  matrix[M, S] Xs;
  vector<lower=0>[M] len;
  array[N] int<lower=1> first;
  array[N] int<lower=1> last;
  array[N] int<lower=0> y;
  vector<lower=0>[P] sd_p;
  vector<lower=0>[S] sd_s;
  real a0_mean;
}
parameters {
  vector[P] thp;
  vector[S] ths;
  real logk;
}
model {
  vector[M] w = log(len) + Xs * ths;
  vector[N] eta;
  for (i in 1:N) eta[i] = log_sum_exp(w[first[i]:last[i]]);
  eta += Xp * thp;
  thp ~ normal(0, sd_p);
  ths[1] ~ normal(a0_mean, sd_s[1]);
  ths[2:S] ~ normal(0, sd_s[2:S]);
  logk ~ normal(0, 2);
  y ~ neg_binomial_2_log(eta, exp(logk));
}

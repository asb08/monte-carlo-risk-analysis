a <- 5
b <- 10
x <- 3
lambda <- 2

set.seed(125)

# Number of simulated scenarios
m <- 100000

# Expectation
EX <- b/(a-1)
EX

# Variance 
VX <- (b^2*a)/((a-1)^2*(a-2))
VX


# Choose variable u, has to be between 0 and 1
u <- 0.5

# The function of Fx and its inverse Fx^-1
X <- (1-(b/(b+x)^a))
X
X_inv <- ((b*((1-u)^(-1/a)-1)))
X_inv

# Generates values for the distribution
V <- runif(m)

# Simulate values for mean and var in the inverse function
F_sim <- (b*((1-V)^(-1/a)-1))
mean(F_sim)
var(F_sim)
hist(F_sim, freq= FALSE)
plot(ecdf(F_sim))

# Empty Vector
S <- vector("numeric",m)
S
N <- rpois(m, lambda) 
N

for (i in 1:m) {
  if (N[i]==0) {
    S[i] <- 0
  }  else {
    S_N <- runif(N[i])
    Xinv_N <- b*((1-S_N)^(-1/a)-1)
    S[i] <- sum(Xinv_N)
  }
}
hist(S)
plot(ecdf(S))
# F(S) is positively skewed

# Mean, variance
mean(S)
var(S)

# Skewness and Kurtosis, with the given functions
# Had to separate into numerator and denominator, as values too large and to avoid confusion
Skew_n <- (1/m)*sum((S-mean(S))^3)
Skew_d <- ((1/m)*sum((S-mean(S))^2))^(3/2)

Skew <- Skew_n / Skew_d
Skew

# Excess kurtosis
Kur_n <- (1/m)*sum((S-mean(S))^4)
Kur_d <- ((1/m)*sum((S-mean(S))^2))^2

Kur <- (Kur_n/Kur_d) - 3
Kur


# Since the estimated mean and variance is positive, looking at the graphs, it matches the distribution being positively skewed
a <- 5
b <- 10
x <- 3
lambda <- 2
m<- 100000

# Simulate the seeds up to set seed 200 to test the montecarlo stability and how estimates vary
Estimate_mean <- vector("numeric",200)
Estimate_var <- vector("numeric", 200)
Estimate_skew <- vector("numeric", 200)
Estimate_kur <- vector("numeric",200)

# poisson simulation for each seed from 1-200
for (j in 1:200){
  set.seed(j)
  S <- vector("numeric",m)
  N <- rpois(m, lambda) 
  for (i in 1:m) {
    if (N[i]==0) {
      S[i] <- 0
    } else {
      S_N <- runif(N[i])
      Xinv_N <- b*((1-S_N)^(-1/a)-1)
      S[i] <- sum(Xinv_N)
    }
  }
  Skew_n <- (1/m)*sum((S-mean(S))^3)
  Skew_d <- ((1/m)*sum((S-mean(S))^2))^(3/2)
  
  Estimate_skew[j] <- Skew_n / Skew_d
  
  Kur_n <- (1/m)*sum((S-mean(S))^4)
  Kur_d <- ((1/m)*sum((S-mean(S))^2))^2
  
  Estimate_kur[j] <- (Kur_n/Kur_d) - 3
  
  Estimate_mean[j] <- mean(S)
  Estimate_var[j] <- var(S)
}

x <- 1:200
y <- Estimate_mean
y1<- Estimate_var
y2 <- Estimate_skew
y3 <- Estimate_kur

# plot graphs to demonstrate how estimates change across each of the 200 seeds
plot(x, y,main = 'Mean Estimate per seed')
plot(x, y1, main = 'Variance Estimate per seed')
plot(x, y2, main = 'Skewness Estimate per seed')
plot(x, y3, main = 'Kurtosis Estimate per seed')

a <- 5
b <- 10
x <- 3
lambda <- 2

set.seed(125)
m <- 100000

# retention level 0.75
u <- 0.75

# severity threshold
X <- (1-(b/(b+x)^a))
X
delta <- ((b*((1-u)^(-1/a)-1)))
delta

# Empty vector
S <- vector("numeric",m)
Sxl <- vector("numeric",m)
N <- rpois(m, lambda) 


for (k in 1:m) {
  if (N[k]==0){
    S[k] <- 0
    Sxl[k] <- 0
  } else{
    S_N <- runif(N[k])
    Xinv_N <- b*((1-S_N)^(-1/a)-1)
    S[k] <- sum(Xinv_N)
    Sxl[k] <- sum(pmin(Xinv_N,delta))
  } 
}

# compare mean, var before and after retention limit
S_mean <- mean(S)
Sxl_mean <-mean(Sxl)
S_var <- var(S)
Sxl_var <- var(Sxl)

# Skewness of S
Skew_n <- (1/m)*sum((S-mean(S))^3)
Skew_d <- ((1/m)*sum((S-mean(S))^2))^(3/2)
Skew <- Skew_n / Skew_d

# Skewness of Sxl
Skew1_n <- (1/m)*sum((Sxl-Sxl_mean)^3)
Skew1_d <- ((1/m)*sum((Sxl-Sxl_mean)^2))^(3/2)
Skew1 <- Skew1_n / Skew1_d

# Kurtosis of S
Kur_n <- (1/m)*sum((S-S_mean)^4)
Kur_d <- ((1/m)*sum((S-S_mean)^2))^2
Kur <- (Kur_n/Kur_d) - 3

# Kurtosis of Sxl
Kur1_n <- (1/m)*sum((Sxl-Sxl_mean)^4)
Kur1_d <- ((1/m)*sum((Sxl-Sxl_mean)^2))^2
Kur1 <- (Kur1_n/Kur1_d) - 3

# The gamma function by making the gamma the subject with the QS equations
gamma <- 1- (Sxl_mean/S_mean)
gamma

# The QS function with the new found gamma
Sqs <- (1-gamma)*S
Sqs
Sqs_mean <- mean(Sqs)
Sqs_var <- var(Sqs)

# Skewness of Sqs
Skew2_n <- (1/m)*sum((Sqs-Sqs_mean)^3)
Skew2_d <- ((1/m)*sum((Sqs-Sqs_mean)^2))^(3/2)
Skew2 <- Skew2_n / Skew2_d

# Kurtosis of Sqs
Kur2_n <- (1/m)*sum((Sqs-Sqs_mean)^4)
Kur2_d <- ((1/m)*sum((Sqs-Sqs_mean)^2))^2
Kur2 <- (Kur2_n/Kur2_d) - 3

# Puts them in a vector
mean <- c(S_mean,Sxl_mean,Sqs_mean)
var <- c(S_var,Sxl_var,Sqs_var)
skewness <- c(Skew,Skew1,Skew2)
kurtosis <- c(Kur,Kur1,Kur2)

# For reading purposes put the functions names on the side
variables <- c("S","Sxl","Sqs")

# The table of Statistics by putting all of it in a data frame
table_summary <- data.frame(variables,mean,var,skewness,kurtosis)
table_summary


r_values <- c(1, 2, 5, 20)

severity_mean <- 1

N <- rpois(m, lambda)

# Aggregate loss S
S <- numeric(m)
for (i in 1:m) {
  if (N[i] > 0) {
    S[i] <- sum(rexp(N[i], rate = 1 / severity_mean))
  }
}


r <- 2

# Gamma mixing variable Theta
Theta <- rgamma(m, shape = r, rate = r / lambda)

# Mixed Poisson frequency M
M <- rpois(m, lambda = Theta)

# Frequency comparison plot
hist(N, breaks = 0:max(N), 
     col = "blue",
     xlim = c(0, 15),
     main = "Frequency Comparison: N vs M (r = 2)",
     xlab = "Number of claims",
     ylab = "Density",
     probability = TRUE)

hist(M, breaks = 0:max(M), 
     col = "orange",
     add = TRUE,
     probability = TRUE
     )

legend("topright",
       legend = c("N ~ Poisson(2)", "M ~ Mixed Poisson"),
       fill = c("blue", "orange"))


for (r in r_values) {
  
  # Simulate Theta and M
  Theta <- rgamma(m, shape = r, rate = r / lambda)
  M <- rpois(m, lambda = Theta)
  
  # Aggregate loss T
  T <- numeric(m)
  for (i in 1:m) {
    if (M[i] > 0) {
      T[i] <- sum(rexp(M[i], rate = 1 / severity_mean))
    }
  }
  
  # Plot comparison
  hist(S,
       col = "blue",
       xlim = c(0, quantile(S, 0.99)),
       main = paste("Aggregate Loss: S vs T (r =", r, ")"),
       xlab = "Total claims",
       ylab = "Density",
       probability = TRUE,
       breaks = 50)
  
  hist(T,
       col = "orange",
       add = TRUE,
       probability = TRUE,
       breaks = 50
       )
  
  legend("topright",
         legend = c("S (Poisson freq)", "T (Mixed Poisson freq)"),
         fill = c("blue", "orange"))
}

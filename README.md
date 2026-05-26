# Description
Model-X cknockoff package used in the calibrated knockoff paper. Not in a production standard shape but good to go.

Authored in 2022-2024 and I do not remember every detail now. But today's AI should be able to figure it out easily.

# Installation
```devtools::install_github("yixiangluo/cknockoff_model-X")```

# Example
```
p <- 100; n <- 300; k <- 15
X <- matrix(rnorm(n*p), n)
Sigma <- diag(p)
nonzero <- sample(p, k)
beta <- 2.5 * (1:p %in% nonzero)
y <- X %*% beta + rnorm(n)
print(which(1:p %in% nonzero))

# Basic usage
result <- cknockoff.MX(X, y, Sigma, alpha = 0.05)
print(result$selected)
```

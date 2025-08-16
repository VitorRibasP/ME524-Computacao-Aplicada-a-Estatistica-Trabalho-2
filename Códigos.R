Newton <- function(hess, gradiente, tol, x, epsilon) {
  i <- 0
  while(sqrt(sum(gradiente(x)^2)) > tol) {
    i <- i + 1
    x  <- x - solve(hess(x) + epsilon*diag(length(x)), gradiente(x))
    print(x) print(sqrt(sum(gradiente(x)^2))}
  return(list("ponto" = x, "iteracoes" = i))}
Bissecao <- function(funcao, dfuncao, ddfuncao, a, b, n_int, tol) {
  for (i in seq(a, b, length.out = n_int)) {
    A <- i
    B <- i + (b-a)/n_int
    if (dfuncao(A)*dfuncao(B) < 0 ){
      while(dfuncao((A+B)/2) > tol){
        if(dfuncao((A+B)/2)*dfuncao(A) < 0) {
          B <- (A+B)/2} else {A <- (A + B)/2}}
      if (ddfuncao((A+B)/2) > 0) {return((A+B)/2)}}}
  sequencia <- seq(a, b, length.out = n_int) 
  return(sequencia[which.min(sapply(sequencia, funcao))])}
LineSearch <- function(hess, gradiente, tol, x, gama, dgama, ddgama, a, b, n_int, epsilon) {
  i <- 0
  while(sqrt(sum(gradiente(x)^2)) > tol) {
    i <- i + 1
    p <- solve(hess(x) + epsilon*diag(length(x)), gradiente(x))
    funcao_gama_k <- function(gama) gama(gama, x, p)
    funcao_dgama_k <- function(gama) dgama(gama, x, p)
    funcao_ddgama_k <- function(gama) ddgama(gama, x, p)
    gamak <- Bissecao(funcao_gama_k, funcao_dgama_k, funcao_ddgama_k, a, b, n_int, 0.1)
    print(gamak)
    x  = x - gamak*p
    print(x)
    print(sqrt(sum(gradiente(x)^2))}
  return(list("ponto" = x, "iteracoes" = i))}
GradientDescent <- function(gradiente, tol, x, gama, dgama, ddgama, a, b, n_int){
  i <- 0
  while(sqrt(sum(gradiente(x)^2)) > tol) {
    i <- i + 1
    p <- gradiente(x)
    funcao_gama_k <- function(gama) gama(gama, x, p)
    funcao_dgama_k <- function(gama) dgama(gama, x, p) 
    funcao_ddgama_k <- function(gama) ddgama(gama, x, p)
    gamak <- Bissecao(funcao_gama_k, funcao_dgama_k, funcao_ddgama_k, a, b, n_int, 0.1)
    print(gamak)
    x  = x - gamak*p
    print(x)
    print(sqrt(sum(gradiente(x)^2)))}
  return(list("ponto" = x, "iteracoes" = i))}

#Primeiro Problema
Misra1a <- data.frame(y = c(10.07, 14.73, 17.94, 23.93, 29.61,
                            35.18, 40.02, 44.82, 50.76, 55.05,
                            61.01, 66.4, 75.47, 81.78),
                      x = c(77.6, 114.9, 141.1, 190.8, 239.9,
                            289, 332.8, 378.4, 434.8, 477.3,
                            536.8, 593.1, 689.1, 760))
gradiente1 <- function(beta) {
  x <- Misra1a$x
  y <- Misra1a$y
  return(c(-2*sum((1 - exp(-beta[2]*x))*(y - beta[1]*(1 - exp(-beta[2]*x)))),
           2*sum((-beta[1]*x*exp(-beta[2]*x))*(y - beta[1]*(1 - exp(-beta[2]*x))))))}
hessiana1 <- function(beta) {
  x <- Misra1a$x
  y <- Misra1a$y
  return(2*matrix(c(
    sum(1 + exp(-beta[2]*x)*(-2 + exp(-beta[2]*x))),
    sum(x*exp(-beta[2]*x)*(-y + 2*beta[1] - 2*beta[1]*exp(-beta[2]*x))), 
    sum(x*exp(-beta[2]*x)*(-y + 2*beta[1] - 2*beta[1]*exp(-beta[2]*x))),
    sum(beta[1]*x^2*exp(-beta[2]*x)*(y - beta[1] + 2*beta[1]*exp(-beta[2]*x)))
  ), 2, 2))}
gama1 <- function(gama, beta, p) {
  x <- Misra1a$x
  y <- Misra1a$y
  return(sum((y- (beta[1] - gama*p[1])*(1 - exp(-x*(beta[2] - gama*p[2]))))^2))}
dgama1 <- function(gama, beta, p) {
  x <- Misra1a$x
  y <- Misra1a$y
  return(2*sum((y - beta[1] + gama*p[1] + beta[1]*exp(-x*(beta[2] - gama*p[2])) - gama*p[1]*exp(-x*(beta[2] - gama*p[2])))
               *(p[1] + beta[1]*p[2]*x*exp(-x*(beta[2] - gama*p[2])) - p[1]*exp(-x*beta[2])*(exp(gama*p[2]*x) + gama*p[2]*x*exp(gama*p[2]*x)))))}
ddgama1 <- function(gama, beta, p) {
  x <- Misra1a$x
  y <- Misra1a$y
  2*sum((p[1] + beta[1]*p[2]*x*exp(-x*(beta[2] - gama*p[2])) - p[1]*exp(-x*beta[2])*(exp(gama*p[2]*x) + gama*p[2]*x*exp(gama*p[2]*x)))^2
        + (y - beta[1] + gama*p[1] + beta[1]*exp(-x*(beta[2] - gama*p[2])) - gama*p[1]*exp(-x*(beta[2] - gama*p[2])))
        * (beta[1]*x^2*p[2]^2*exp(-x*(beta[2] - gama*p[2])) - p[1]*exp(-x*beta[2])*(2*x*p[2]*exp(x*gama*p[2]) + gama*x^2*p[2]^2*exp(x*gama*p[2])))}
#Implementacoes
Newton(hessiana1, gradiente1, 0.01, c(500, 0.0001), 1e-3)
LineSearch(hessiana1, gradiente1, 0.01, c(500, 0.0001), gama1, dgama1, ddgama1, 0, 100, 1000, 1e-3)
GradientDescent(gradiente1, 0.01, c(500, 0.0001), gama1, dgama1, ddgama1, 1e-8, 1, 1000)
Newton(hessiana1, gradiente1, 0.01, c(250, 0.0005), 1e-3)
LineSearch(hessiana1, gradiente1, 0.01, c(250, 0.0005), gama1, dgama1, ddgama1, 0, 100, 100000, 1e-3)
GradientDescent(gradiente1, 0.01, c(250, 0.0005), gama1, dgama1, ddgama1, 1e-6, 10, 1000)

#Segundo Problema
Thurber <- data.frame(y = c(80.574, 84.248, 87.264, 87.195, 89.076, 89.608,
                            89.868, 90.101, 92.405, 95.854, 100.696, 101.06,
                            401.672, 390.724, 567.534, 635.316, 733.054,
                            759.087, 894.206, 990.785, 1090.109, 1080.914,
                            1122.643, 1178.351, 1260.531, 1273.514, 1288.339,
                            1327.543, 1353.863, 1414.509, 1425.208, 1421.384,
                            1442.962, 1464.35, 1468.705, 1447.894, 1457.628),
                      x = c(-3.067, -2.981, -2.921, -2.912, -2.84, -2.797,
                            -2.702, -2.699, -2.633, -2.481, -2.363, -2.322,
                            -1.501, -1.46, -1.274, -1.212, -1.1, -1.046,
                            -0.915, -0.714, -0.566, -0.545, -0.4, -0.309,
                            -0.109, -0.103, 0.01, 0.119, 0.377, 0.79, 0.963,
                            1.006, 1.115, 1.572, 1.841, 2.047, 2.2))
gradiente2 <- function(beta) {
  a <- beta[1] + beta[2]*Thurber$x + beta[3]*Thurber$x^2 + beta[4]*Thurber$x^3
  b <- 1 + beta[5]*Thurber$x + beta[6]*Thurber$x^2 + beta[7]*Thurber$x^3
  return(2*c( 
    sum((Thurber$y - a/b)*(-1/b)), sum((Thurber$y - a/b)*(-Thurber$x/b)), 
    sum((Thurber$y - a/b)*(-Thurber$x^2/b)), sum((Thurber$y - a/b)*(-Thurber$x^3/b)),
    sum((Thurber$y - a/b)*(Thurber$x*a/b^2)), sum((Thurber$y - a/b)*(Thurber$x^2*a/b^2)), sum((Thurber$y - a/b)*(Thurber$x^3*a/b^2))))}
hessiana2 <- function(beta) {
  a <- beta[1] + beta[2]*Thurber$x + beta[3]*Thurber$x2 + beta[4]*Thurber$x^3
  b <- 1 + beta[5]*Thurber$x + beta[6]*Thurber$x^2 + beta[7]*Thurber$x^3
  c <- 1/b^2
  d <- (Thurber$y - a/b)/b^2 - a/b^3 
  e <- a^2/b^4 - 2*a*(Thurber$y - a/b)/b^3
  matriz <- matrix(NA, 7, 7)
  matriz[,1] <- c(
    sum(c), sum(Thurber$x*c), sum(Thurber$x^2*c), sum(Thurber$x^3*c),
    sum(Thurber$x*d), sum(Thurber$x^2*d), sum(Thurber$x^3*d))
  matriz[2:7, 2] <- c(
    sum(Thurber$x^2*c), sum(Thurber$x^3*c), sum(Thurber$x^4*c),
    sum(Thurber$x^2*d), sum(Thurber$x^3*d), sum(Thurber$x^4*d))
  matriz[3:7, 3] <- c(
    sum(Thurber$x^4*c), sum(Thurber$x^5*c), sum(Thurber$x^3*d),
    sum(Thurber$x^4*d), sum(Thurber$x^5*d))
  matriz[4:7, 4] <- c(sum(Thurber$x^6*c), sum(Thurber$x^4*d), 
                      sum(Thurber$x^5*d), sum(Thurber$x^6*d))
  matriz[5:7, 5] <- c(
    sum(Thurber$x^2*e), sum(Thurber$x^3*e), sum(Thurber$x^4*e))
  matriz[6:7,6] <- c(sum(Thurber$x^4*e), sum(Thurber$x^5*e))
  matriz[7,7] <- sum(Thurber$x^6*e)
  for (i in 2:7) {for (j in 1:(i-1)) {matriz[j,i] <- matriz[i,j]}}
  return(2*matriz)}
gama2 <- function(gama, beta, p) {
  a <- beta[1] + beta[2]*Thurber$x + beta[3]*Thurber$x^2 + beta[4]*Thurber$x^3
  b <- p[1] + p[2]*Thurber$x + p[3]*Thurber$x^2 + p[4]*Thurber$x^3
  c <- 1 + beta[5]*Thurber$x + beta[6]*Thurber$x^2 + beta[7]*Thurber$x^3
  d <- p[5]*Thurber$x + p[6]*Thurber$x^2 + p[7]*Thurber$x^3
  return(sum((Thurber$y - (a-gama*b)/(c - gama*d))^2))}
dgama2 <- function(gama, beta, p) {
  a <- beta[1] + beta[2]*Thurber$x + beta[3]*Thurber$x^2 + beta[4]*Thurber$x^3
  b <- p[1] + p[2]*Thurber$x + p[3]*Thurber$x^2 + p[4]*Thurber$x^3
  c <- 1 + beta[5]*Thurber$x + beta[6]*Thurber$x^2 + beta[7]*Thurber$x^3
  d <- p[5]*Thurber$x + p[6]*Thurber$x^2 + p[7]*Thurber$x^3
  return(2*sum(
    (Thurber$y - (a - gama*b)/(c - gama*d))*(-(b*c - a*d)/(c - gama*d)^2)))}
ddgama2 <- function(gama, beta, p) {
  a <- beta[1] + beta[2]*Thurber$x + beta[3]*Thurber$x^2 + beta[4]*Thurber$x^3
  b <- p[1] + p[2]*Thurber$x + p[3]*Thurber$x^2 + p[4]*Thurber$x^3
  c <- 1 + beta[5]*Thurber$x + beta[6]*Thurber$x^2 + beta[7]*Thurber$x^3
  d <- p[5]*Thurber$x + p[6]*Thurber$x^2 + p[7]*Thurber$x^3
  return(2*sum(((b*c - a*d)/(c - gama*d)^2)^2 + 
                 (Thurber$y - (a - gama*b)/(c - gama*d))*
                 ((-2*b*c*d +  2*a*d*d)/(c - gama*d)^3)))}
#Implementacoes
Newton(hessiana2, gradiente2, 1, c(1000, 1000, 400, 40, 0.7, 0.3, 0.03), 1e-8)
LineSearch(hessiana2, gradiente2, 1, c(1000, 1000, 400, 40, 0.7, 0.3, 0.03), gama2, dgama2, ddgama2, 1e-8, 1, 8000, 1e-8)
GradientDescent(gradiente2, 1, c(1000, 1000, 400, 40, 0.7, 0.3, 0.03), gama2, dgama2, ddgama2, 1e-6, 1, 100)
Newton(hessiana2, gradiente2, 1, c(1300, 1500, 500, 75, 1, 0.4, 0.05), 1e-8)
LineSearch(hessiana2, gradiente2, 1, c(1300, 1500, 500, 75, 1, 0.4, 0.05), gama2, dgama2, ddgama2, 0, 1, 10000, 1e-6)
GradientDescent(gradiente2, 0.1, c(1300, 1500, 500, 75, 1, 0.4, 0.05), gama2, dgama2, ddgama2, 1e-8, 1, 10)
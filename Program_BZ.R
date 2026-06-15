#Obtaining ARL1 by Monte Carlo simulation (EWMA)

library(pracma)
clear()
tic()
runs <- 50000000
n <- 5
u  <- 0
sd <- 0.2

lambda = 0.25
GG <- matrix(0, runs, 1)

U = 5.63732021034467
L = 4.62516402597903
cont = 0
cont1 = 0
cont2 = 0
for (i in 1:runs) {
  D <- c()
  s1 <- 0
  Ra = 5.10100670013378
  while (s1 < 1) {
    RR <- rlnorm(n, u, sd)
    R = sum(RR)
    z = lambda * R + (1 - lambda) * Ra
    if (z >= L & z <= U) {
      D <- rbind(D, 1)
      cont = cont + 1
      s1 <- 0
      
    }
    
    if (z > U | z < L) {
      D <- rbind(D, 1)
      s1 <- s1 + 1
      if (z < L) {
        cont1 = cont1 + 1
        cont = cont + 1
      }
      if (z > U) {
        cont2 = cont2 + 1
        cont = cont + 1
      }
      
    }
    
    Ra = z
  }
  
  
  GG[i, 1] = sum(D)
  
}

ARL = mean(GG[, 1])

cat('ARL=', ARL, "\n")
cat('P1=', cont1 / cont, "\n")
cat('P2=', cont2 / cont, "\n")
toc()
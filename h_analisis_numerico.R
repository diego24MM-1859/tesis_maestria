# Script del analisis numerico del modelo de H, despues de las correciones de mi tesis
library(deSolve)      # Para resolver ODEs
library(GGally)       # Graficar histogramas en la diagonal
library(tidyverse)    # Graficos
library(phaseR)       # Para graficar el plano fase
library(plotly)       # Graficos en 3D
library(randtoolbox)  # Secuencias de Sobol

#------------------------------------------------------------------------------- Generacion de secuencias de Sobol
#-------------------------------------------------------------------------------
p20 <- 1048576 # la 20va potencia de 2, ya que Sobol funciona mejor con potencias de 2
p10 <- 1024 # potencia de prueba

# Secuencias unitarias de Sobol, entre 0 y 1. Con p19 filas y 5 columnas, que corresponden a las dimensiones, i.e. mis parametros
uni_h <- sobol(n = p20, dim = 6, scrambling = 0, seed = 4980)
uni_h <- as.matrix(uni_h)
colnames(uni_h) <- c("a", "b", "d", "k", "m", "n")

# Mis parametros estan en el espacio unitario, ahora las transformare a la escala real, tomando en consideracion que b, k y m estan en escala logaritmica 
# a
a <- 0.25 * sobol_h[,1]

# b
b <- 10^(log10(0.1) + sobol_h[,2] * (log10(200) - log10(0.1)))

# d
d <- 10^(log10(0.01) + sobol_h[,5] * (log10(0.1) - log10(0.01)))

# Parametro fijo
g <- 1

# k
k <- 10^(log10(0.1) + uni_h[,4] * (log10(200) - log10(0.1)))

# m
m <- 10^(log10(0.01) + sobol_h[,5] * (log10(0.1) - log10(0.01)))

# n
n <- 1 + 9 * sobol_h[,3]

# Matriz con los parametros muestreados con Sobol
muestreo_h <- data.frame(a = a, b = b, d = d, k = k, m = m, n = n)
head(muestreo_h)
summary(muestreo_h)

#-------------------------------------------------------------------------------
# Encontrando las raices del modelo, con el metodo de acotacion de raices mediante barrido
# Pasos previos
# Matriz con los valores limite de los parametros
# Matriz con los valores limite de los parametros
l <- matrix(c(0, 0.25, # Limite Alpha
              0.1, 200, # Limite Beta
              1, 10, # Limite N
              0.1, 200, # Limite K
              0.01, 0.1, # Limite Mu
              0.01, 0.1 # Limite Delta
), ncol = 2, byrow = TRUE)

# Recordando que l es la matriz con los numeros min y max de los parametros en escala logaritmica, partiendo de 0 hasta el maximo # posible de Smax = 1
s <- seq(0, 1, by = 0.001)

# Raices, con un maximo de 3
r <- matrix(NA, nrow = p29, ncol = 3)

# Ciclo for
 for(i in seq_len(p20)) {
# Para conocer el avance de mi codigo  
   if (i==5000 | i==10000 | i==50000 | i==100000 | i==150000 | i==200000 |         i==250000 | i==300000 | i==350000| i==400000 | i==450000 | i==500000 |          i==600000 | i==700000 | i==800000 | i==900000 | i==950000) {
     print(i)
   }
  
 a <- muestreo_h[i,1]
 b <- muestreo_h[i,2]
 d <- muestreo_h[i,3]
 k <- muestreo_h[i,4]
 m <- muestreo_h[i,5]
 n <- muestreo_h[i,6]
  
# Funcion de overleaf. Tomando en cuenta que S es un vector, f tambien lo es, i.e. se evalua f para todos los valores de S. En un ciclo for lo hace para distintos valores de los parametros en cada ciclo 
 f <- m * (((b * (a + (1 - a) * s))^n) / (((b * (a + (1 - a) * s))^n) + ((k^n)   * (g^n)))) * (1 - s) - (d * s)
  
# Multiplicacion vectorial donde se guardan las raices, si el producto da negativo hubo cambio de signo
 idx <- which(f[1:(length(f) - 1)] * f[-1] <= 0)
 ri  <- s[idx]
  
# Solo guardando como maximo 3 raices 
   if (length(ri) > 3) {
   cat(paste0("Error - iteración ", i, ": más de 3 raíces.\n"))
   break
   }
  
# Guardando en un vector las raices  
 r[i, seq_along(ri)] <- ri
 } # Se acaba el ciclo for

#------------------------------------------------------------------------------Grafico de muestreo general
#------------------------------------------------------------------------------
# Creando un nuevo dataset sin el logaritmo
muestreo_h_log <- muestreo_h
muestreo_h_log$b <- log10(muestreo_h_log$b)
muestreo_h_log$d <- log10(muestreo_h_log$d)
muestreo_h_log$k <- log10(muestreo_h_log$k)
muestreo_h_log$m <- log10(muestreo_h_log$m)

colnames(muestreo_h) <- c("α","β Log10","δ Log10","K Log10","μ Log10","n")
colnames(muestreo_h_log) <- c("α","β Log10","δ Log10","K Log10","μ Log10","n")

ggpairs(muestreo_h_log[1:10000,1:5], # Matriz
        columns = 1:5, # Todos los parametros
        diag = list(continuous = wrap("barDiag")), # Histogramas en la diagonal
        upper = "blank",
        title = NULL, switch = "both") # cambia de posicion las etiquetas asi se ve mejor

#------------------------------------------------------------------------------Separando los casos monoestables de los biestables
#------------------------------------------------------------------------------
# ib_h guarda los casos en el que hubo 3 raices, posible biestabilidad
ib_h <- which(!is.na(r[,3]))

# Añadiendo un vector donde indique si la corrida dio un caso mono o bis
Estabilidad <- vector()

for (i in seq_len(p20)) {
  if (is.na(r[i,3])) {
    Estabilidad <- c(Estabilidad, "Monoestable")} else {
      Estabilidad <- c(Estabilidad, "Biestable")
    }
}

# Añadiendo etiquetas a los datos
muestreo_h_log <- cbind(muestreo_h_log, Estabilidad)

# Separando los casos monoestables
p_mono_h <- dplyr::filter(muestreo_h_log, Estabilidad == "Monoestable")

# Añadiendo una etiquete a los casos biestables
p_bis_h <- dplyr::filter(muestreo_h_log, Estabilidad == "Biestable")

#------------------------------------------------------------------------------
# Linealizacion del modelo RP para verificar biestabilidad
#------------------------------------------------------------------------------
# r_bis tiene todas las raices potencialmente biestables de r
r_bis <- vector("numeric")
r_bis <- r[ib_h, 1:3] 

# List donde se guardara los resultados de los eigenvalores
eigen_h <- list()
es_h <- vector("character")

# Ciclos for para evaluar sistematicamente la matriz jacobiana en los puntos de equilibrio (obtenidos por el algoritmo de arriba). El primer ciclo for evaluara para todos los casos con 3 raices 
 for (i in seq_along(ib_rp)) { 
# El segundo ciclo for lo hara para las 3 raices j de cada i. Las raices j de  cada i se evaluara con los mismos parametros y solo cambiara el elemento j (raiz de S). Despues se pasara al proximo i y asi sucesivamente. Al final tendre la estabilidad de cada estado estacionario para los potenciales casos biestables (que vendran en grupos de 3) 
  for (j in 1:3) {
# Evaluando en la matriz Jacobiana (ME FALTA MODIFICARLA, LA CORRECTA ESTA EN EL SCRIPT PF_TB_NUMERICAL_ANALYSIS)     
  jaco_h <- matrix(c(-g, ((10^p_bis_rp[i,2] * ((p_bis_rp[i,5]) *                 ((10^p_bis_rp[i,3])^(p_bis_rp[i,5])) * (r_bis[i,j]^((p_bis_rp[i,5]) - 1        )))) / (((r_bis[i,j] ^ (p_bis_rp[i,5])) + ((10^p_bis_rp[i,3])^                 (p_bis_rp[i,5])))^2)) * (1 - p_bis_rp[i,1]), 10^p_bis_rp[i,4], -g),            nrow = 2, ncol = 2, byrow = TRUE)
# Sacando los eigenvalores y eigenvectores
  eigen_h <- c(eigen_h, eigen(jaco_h))
  }
 }

# Clasificando los puntos de equilibrio segun el signo de sus eigenvalores. Si solo tienen parte real y ambos eigenvalores son  + entonces es un repulsor, ambos negativos es un atractor y con signos opuestos es un punto silla
 for (i in seq_along(eigen_h)) {
# Evaluando la estabilidad de los dos eigenvalores
  for (j in 1:2) {
    if (is.vector(eigen_h[[i]]) & j == 1 & eigen_h[[i]][j] < 0 &                   eigen_h[[i]][j+1] < 0) {
    es_h <- c(es_h, "Atractor")
    } else if (is.vector(eigen_h[[i]]) & j == 1 & eigen_h[[i]][j] > 0 &            eigen_h[[i]][j+1] > 0) {
    es_h <- c(es_h, "Repulsor")
    } else if (is.vector(eigen_h[[i]]) & j==1 & eigen_h[[i]][j]                    * eigen_h[[i]][j+1] < 0) {
    es_h <- c(es_h, "Punto Silla")
    } else {es_h <- c(es_h, "Complejo")} 
  }
 }

# Agrupando las estabilidades de cada raiz, en conjuntos de tres (como originalmente estaban), que son los casos biestables
es_g_h <- vector("character")
es_h2 <- es_h

 for (i in seq_along(eigen_rp)/2) {
   if (es_h2[1]=="Atractor" & es_h2[2]!="Atractor" & es_h2[3]=="Atractor") {      es_g_h <- c(es_g_h, "Biestable")
   } else {
   es_g_h <- c(es_g_h, "No biestable")
   }
# Continua el ciclo for    
 es_h2 <- es_h2[4:length(es_h2)] 
 }

# Elimino el ultimo elemento que pone de mas mi algoritmo por como esta diseñado
es_g_h <- es_g_h[-length(es_g_h)]  

# Aqui me quede editando
#-----------------------------------------------------------------------------
# Validacion de un caso biestable con simulacion de EDOs
#-----------------------------------------------------------------------------
# Seleccionamos un indice al azar dentro de ib
i_sel <- sample(1:length(ib_rp), 1)

# Parametros y raices asociados a ib
a <- p_bis_rp[4, 1] 
b <- 10^p_bis_rp[4, 2]
k <- 10^p_bis_rp[4, 3]
m <- 10^p_bis_rp[4, 4]
n <- p_bis_rp[4, 5]
r_i <- r[15,]

# Condiciones iniciales (CI) (sistemas de tres raíces), teniendo 2 CIs por raiz excepto en el primer caso. Las CIs son arbitrarias
xi <- c(r_i[1]/2, r_i[1], (r_i[1] + r_i[2])/2, r_i[2], (r_i[2] + r_i[3])/2,
        r_i[3], r_i[3]*1.5)

# Parametros para deSolve y tiempo, length.out te divide el tiempo en n cantidades, aqui p.ej. va de 0 a 20 y ese intervalo lo divide simetricamente en 500 partes. Por lo que length(times) = 500
parms <- list(a = a, b = b, g = g, k = k, m = m, n = n)
times <- seq(0, 20, 0.1)

# Definimos la función de las EDOs
ode_rp <- function(t, state, parms) {
  with(as.list(c(state, parms)), {# Las funciones son como vienen en el  documento de Reporte_Modelos, x1 = A & x2 = S 
    dx1 <- b * (a + (1 - a) * (x2^n / (x2^n + k^n))) - g * x1
    dx2 <- m * x1 - g * x2
    list(c(dx1, dx2))
  })
}

# Preparamos el grafico
plot(NA, xlim = c(0,20), ylim = range(c(xi, r_i)), xlab = "Tiempo", ylab = "Concentración", main = "Simulación de un caso bistable")

# Simulamos para cada condición inicial
for(x0_val in xi) {
  y0 <- c(x1 = (b * (a + (1 - a) * (x0_val^n / (x0_val^n + k^n))))/g, x2 =       x0_val) 
  # X1 sale de despejar a A en la eq. 1 del reporte modelos, mis eq que siempre uso. X2 solo se iguala a S, pero se pone con otra variable porque en el codigo S es un vector y ya cuenta con elementos. X1 = A; X2 y X0_val = S (en el enunciado de arriba),entonces y0 es un vector cuyos componetes son y0=(X1,X2) = (A,S)     
  out <- ode(y = y0, times = times, func = ode_rp, parms = parms)
  lines(out[,"time"], out[,"x2"], lwd = 2)
}

# Añadimos lineas horizontales en las raíces
abline(h = r_i, lty = 2, col = "red", lwd = 2) 

#-----------------------------------------------------------------------------
# Plano fase
#-----------------------------------------------------------------------------
# Asigno valores aleatorios a los parametros,en el rango ya definido
i_sel <- sample(1:length(ib_rp), 1)
a <- p_bis_rp[4,1] 
b <- 10^p_bis_rp[4,2]
g <- 1
k <- 10^p_bis_rp[4,3]
m <- 10^p_bis_rp[4,4]
n <- p_bis_rp[4,5]

# En forma de lista para DeSolve
parms <- list(a = a, b = b, g = g, k = k, m = m, n = n)

# Aqui cambie el nombre de las variables x == A; y == S
ode_rp_pp <- function(t,S,parms){
  a <- parms[1]
  b <- parms[2]
  g <- parms[3]
  k <- parms[4]
  m <- parms[5]
  n <- parms[6]
  # Variables 
  A <- S[1]
  S <- S[2]
  # Funcion a evaluar, vienen en el documento de Overleaf 
  dS <- c(b * (a + (1 - a) * ((S^n) / (S^n + (k^n)))) - g * A, m * A - g * S)
  list(c(dS))
}

a_max <- (b / g) * 2
s_max <- ((m * b)/(g^2)) * 2

# Plano fase, xlim viene los limites de A (0,xmax), ylim = limites de S (0, ymax), tend = The value of the independent variable to end any subsequent numerical integrations at
flowField(ode_rp_pp, xlim = c(0, a_max), ylim = c(0, s_max), parameters = c(a,b,g,k,m,n), system = "two.dim", points = 21, col = "gray", arrow.type = "equal", arrow.head = 0.05, frac = 1, add = FALSE, xlab = "A", ylab = "S")

par(lwd = 2) # Ajusto tamaño de las nullclines y mainfolds

nullclines(ode_rp_pp, xlim = c(0,a_max), ylim = c(0,s_max), parameters = c(a,b,g,k,m,n), points = 101, col = c("blue", "cyan"), add = TRUE, add.legend = FALSE) 

drawManifolds(ode_rp_pp, y0 = NULL, parameters = c(a,b,g,k,m,n), tstep = 0.1, tend = 1000, col = c("green", "red"), add.legend = TRUE, add = TRUE)

#------------------------------------------------------------------------------Graficos de los casos biestables                                               #------------------------------------------------------------------------------
# ggpairs de los casos biestables, con escala logaritmica
ggpairs(p_bis_rp, columns = 1:5,  # Matriz con todos los parametros
        diag = list(continuous = wrap("barDiag")), # Histogramas en la diagonal
        upper = "blank", 
        title = "Casos biestables - Modelo Retroalimentacion Positiva",                switch = "both") # Cambia de posicion las etiquetas, asi se ve mejor

# Hago un subconjunto de monoestables equivalente a los casos biestables 
le <- length(ib_rp)
le2 <- sample(1:nrow(p_mono_rp),le)
p_mono_rp2 <- p_mono_rp[le2, 1:6]

# Uno ambos datasets, me servira para el pca
rp_pca <- rbind(p_mono_rp2, p_bis_rp)
colnames(rp_pca) <- names(p_bis_rp)

# Funcion para poner los histogramas sin area
my_density <- function(data, mapping){
  ggplot(data = data, mapping = mapping) +
    geom_density(alpha = 1) +
    theme_minimal()
}

# ggpairs separando por colores su estabilidad, se tomo un subconjunto de los datos monoestables que fue igual al conjunto total de casos biestables
fig3 <- ggpairs(rp_pca, upper = "blank", diag = list(continuous = my_density),
                title = NULL, switch = "both", ggplot2::aes(colour = Estabilidad))   
fig3

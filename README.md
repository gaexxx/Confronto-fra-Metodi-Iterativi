# Confronto fra metodi iterativi per la soluzione di un sistema lineare


## Descrizione

Questo progetto, sviluppato per il corso di calcolo numerico, analizza e confronta diversi **metodi iterativi stazionari** per l’approssimazione della soluzione del sistema lineare 

$Ax=b$

dove:

```matlab
A = toeplitz([-1 1/6 -1/8 zeros(1,5)]);
b = A * ones(8,1);
```

assumendo una tolleranza pari a $10^{-10}$ e scegliendo come stima iniziale il vettore nullo $x_0 \in \mathbb{R}^8$


```matlab
tol = 1.e-10
x0 = zeros(8,1)
```

## Esecuzione

Aprire MATLAB e lanciare:
```bash
main.m
```
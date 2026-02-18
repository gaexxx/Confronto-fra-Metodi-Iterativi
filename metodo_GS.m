function [x, errs, iter, flag] = metodo_GS(A, x, b, maxit, tol)

%{
La funzione risolve il sistema lineare Ax=b mediante il metodo di Gauss-Seidel
Input:
A       matrice quadrata non singolare
x       vettore stima iniziale
b       vettore termine noto
max_it  numero massimo di iterazioni
tol     tolleranza sull'errore

output:
x       vettore approssimazione finale della soluzione
errs    vettore dei residui relativi
iter    numero di iterazioni
flag    0 convergenza, 1 non convergenza
%}


flag = 0;

% Matrici P, N per Gauss-Seidel 
P = tril(A);

% Controllo applicabilità
if det(P) == 0
    errs = []; iter = 0; flag = 1; return;
end

N = -triu(A,1);

% Iterazioni del metodo Gauss-Seidel
for iter = 1:maxit                       
    x_old = x;
    x= P \ (N * x_old + b);   

    % calcolo residuo relativo
    r = b - A*x;
    errs(iter) = norm(r) / max(norm(b), eps);

    % calcolo step relativo
    % errs(iter) = norm(x - x_old) / max(norm(x), eps);

    if errs(iter) <= tol, return, end  
end

flag=1;                            
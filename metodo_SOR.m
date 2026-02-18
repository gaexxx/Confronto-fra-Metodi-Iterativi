function [x, errs, iter, flag] = metodo_SOR(A, x, b, omega, maxit, tol)

%{
La funzione risolve il sistema lineare Ax=b mediante il metodo SOR (Successive Over-Relaxation)
Input:
A       matrice quadrata non singolare
x       vettore stima iniziale
b       vettore termine noto
omega   parametro di rilassamento
max_it  numero massimo di iterazioni
tol     tolleranza sull'errore

output:
x       vettore approssimazione finale della soluzione
errs    vettore dei residui relativi
iter    numero di iterazioni
flag    0 convergenza, 1 non convergenza
%}

flag = 0;

% Matrici per splitting
D = diag(diag(A));
L = tril(A,-1);
U = triu(A,1);

P = D + omega * L;

% Controllo applicabilità
if det(P) == 0
    errs = []; iter = 0; flag = 1; return;
end

% Iterazioni del metodo SOR
for iter = 1:maxit 
    x_old = x; 
    x = P \ (omega*b - (omega*U + (omega-1)*D)*x_old); 

    % calcolo residuo relativo
    r = b - A*x;
    errs(iter) = norm(r) / max(norm(b), eps);
    
    % calcolo step relativo
    % errs(iter) = norm(x - x_old) / max(norm(x), eps);
    
    if errs(iter) <= tol, return, end
end

flag = 1;  
end
function [x, errs, iter, flag] = metodo_richardson(A, x, b, alpha, maxit, tol)
%{
La funzione risolve il sistema lineare Ax=b mediante il metodo di Richardson
Input:
A       matrice quadrata non singolare
x       vettore stima iniziale
alpha   parametro di accelerazione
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

% Iterazioni del metodo di Richardson
for iter = 1:maxit
    x_old = x;
    r = b - A * x_old;
    x = x_old + alpha * r;
    
    % calcolo residuo relativo
    errs(iter) = norm(r) /  max(norm(b), eps);

    % Calcolo step relativo
    %errs(iter) = norm(x - x_old) / max(norm(x), eps);
    
    if errs(iter) <= tol, return, end
end

flag = 1; 
end

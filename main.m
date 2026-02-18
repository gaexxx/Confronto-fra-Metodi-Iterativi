clear all; close all; clc;

%Dati
A = toeplitz([-1 1/6 -1/8 zeros(1,5)]);
b = A * ones(8,1);
tol = 1.e-10;
x0 = zeros(8,1);
maxit = 1000;

fprintf('Confronto dei raggi spettrali e della velocità di convergenza\n'); 

% splitting
D = diag(diag(A)); 
L = tril(A, -1);
U = triu(A, 1);

% Raggio spettrale Jacobi
Bj = -D \ (L+U);   
raggio_jacobi = max(abs(eig(Bj))); 
fprintf('Raggio spettrale Jacobi: %.4f (Converge? %d)\n', raggio_jacobi, raggio_jacobi<1);

% Raggio spettrale Gauss-Seidel
Bgs = -(D+L) \ U;
raggio_Gauss = max(abs(eig(Bgs)));
fprintf('Raggio spettrale GS:     %.4f (Converge? %d)\n', raggio_Gauss, raggio_Gauss<1);

% Raggio spettrale SOR con calcolo di omega ottimale
calc_omega = 0.01:0.01:1.99; 
                          
for i = 1:length(calc_omega)
    w = calc_omega(i); 
    M_sor = D + w * L;
    N_sor = (1 - w) * D - w * U;
    B_sor = M_sor \ N_sor;
    rho = max(abs(eig(B_sor)));
    rho_SOR(i) = rho;
    if rho < 1
        iter_stim_SOR(i) = log(tol) / log(rho); 
    end
end

[~, idx] = min(iter_stim_SOR); 
omega_opt = calc_omega(idx);
raggio_SOR = rho_SOR(idx);

fprintf('Raggio spettrale SOR (w=%.2f): %.4f (Converge? %d)\n', omega_opt, raggio_SOR, raggio_SOR<1);

% Raggio spettrale Richardson con calcolo di alpha ottimale
autovalori = eig(A);
lambda_max = max(autovalori);
lambda_min = min(autovalori);

if issymmetric(A) && (all(autovalori > 0) || all(autovalori < 0))
    alpha_opt = 2 / (lambda_max + lambda_min);
else
    warning('Matrice Indefinita per Richardson');
    fprintf('Richardson stazionario non può convergere.\n');
    alpha_opt = 0; 
end

B_rich = eye(size(A)) - alpha_opt * A;
raggio_Rich = max(abs(eig(B_rich))); 

fprintf('Raggio spettrale Richardson: %.4f (Converge? %d)\n', raggio_Rich, raggio_Rich<1);

% Stima iterazioni teoriche
iter_stimate_Jac = log(tol) / log(raggio_jacobi);
fprintf('Iterazioni stimate Jacobi: ~%d\n', ceil(iter_stimate_Jac)); 
iter_stimate_Gauss = log(tol) / log(raggio_Gauss);
fprintf('Iterazioni stimate Gauss: ~%d\n', ceil(iter_stimate_Gauss));
iter_stimate_SOR = iter_stim_SOR(idx);
clear iter_stim_SOR
fprintf('Iterazioni stimate SOR: ~%d\n', ceil(iter_stimate_SOR));
iter_stimate_Rich = log(tol) / log(raggio_Rich);
fprintf('Iterazioni stimate Richardson: ~%d\n', ceil(iter_stimate_Rich));

% --- ESECUZIONE DEI METODI ---
fprintf('\n--- ESECUZIONE ---\n');

% 1. Jacobi
[x_J, err_J, iter_J, flag_J] = metodo_jacobi(A, x0, b, maxit, tol);
fprintf('Jacobi: \t%d iterazioni\t%d iterazioni teoriche\n', iter_J, ceil(iter_stimate_Jac));

% 2. Gauss-Seidel
[x_GS, err_GS, iter_GS, flag_GS] = metodo_GS(A, x0, b, maxit, tol);
fprintf('Gauss-Seidel: \t%d iterazioni\t%d iterazioni teoriche\n', iter_GS, ceil(iter_stimate_Gauss));

% 3. SOR
[x_SOR, err_SOR, iter_SOR, flag_SOR] = metodo_SOR(A, x0, b, omega_opt, maxit, tol);
fprintf('SOR (w=%.2f): \t%d iterazioni\t%d iterazioni teoriche\n', omega_opt, iter_SOR, ceil(iter_stimate_SOR));

% 4. Richardson
[x_R, err_R, iter_R, flag_R] = metodo_richardson(A, x0, b, alpha_opt, maxit, tol);
fprintf('Richardson: \t%d iterazioni\t%d iterazioni teoriche\n', iter_R, ceil(iter_stimate_Rich));

% --- 4. CONFRONTO GRAFICO ---
figure;
semilogy(1:iter_J, err_J, 'b-', 'LineWidth', 2); hold on;
semilogy(1:iter_GS, err_GS, 'r-', 'LineWidth', 2);
semilogy(1:length(err_SOR), err_SOR, 'g-', 'LineWidth', 2);
semilogy(1:iter_R, err_R, 'c-', 'LineWidth', 2);
legend('Jacobi', 'Gauss-Seidel', 'SOR', 'Richardson');
xlabel('Iterazioni');
ylabel('Residuo relativo');
title('Confronto convergenza metodi iterativi');
grid on;
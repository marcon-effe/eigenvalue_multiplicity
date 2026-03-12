%% main.m
% Questo script permette di specificare gli autovalori e le relative
% molteplicità algebrica e geometrica, per costruire la matrice A = Qᵀ * J * Q.
% La funzione esterna "jordan.m" si occupa di generare J secondo le specifiche.

clear; clc; close all;

%% 1) Parametri per il metodo di Newton (impostabili)
tol   = 1e-7;   % Tolleranza per il criterio d'arresto
it    = 10;     % Numero di iterazioni base per il metodo di Newton
maxit = 50;     % Numero massimo di iterazioni per il Newton modificato

%% 2) Parametri per i test
% 1) Basse molt, cluster: l=[2, 2.1, 2.2] alg=[2, 2, 1] geo=[2, 2, 1] l0= [1.95,2.09,2.22]
% 2) Alte molt, cluster: l=[2, 2.1, 2.2] alg=[4, 5, 6] geo=[4, 5, 6] l0= [1.98,2.09,2.21]
% 3) Basse molt, no cluster: l=[2, 5, 9] alg=[2, 2, 1] geo=[2, 2, 1] l0= [1.5,5.5,9.5]
% 4) Alte molt, no cluster: l=[2, 5, 9] alg=[5,6,6] geo=[5,6,6] l0= [1.7,5.3,9.3]
% 5) non diag, Basse molt, cluster l=[4, 4.1, 4.2] alg=[2,1,2] geo=[1,1,2] l0= [3.95, 4.09, 4.21]
% 6) non diag, Alte molt, no cluster l=[1, 5, 12] alg=[5,4,3] geo=[4,4,2] l0= [0.7, 4.69, 12.3]

unique_eigs       = [2, 5, 9];
alg_mults_desired = [2, 2, 1];
geo_mults_desired = [2, 2, 1];

%% 3) Creazione della matrice di Jordan (con funzione apposita)
J = jordan(unique_eigs, alg_mults_desired, geo_mults_desired);
disp('Matrice di Jordan J:');
disp(J);

%% 4) Creazione della matrice ortonormale Q e costruzione di A = Qᵀ * J * Q
rng(0);  % Per rendere i risultati ripetibili
n = size(J,1);
[Q, ~] = qr(randn(n,n));  % Otteniamo una matrice ortonormale
A = Q' * J * Q;
disp('Matrice A = Qᵀ * J * Q:');
disp(A);

%% 5) Definizione dei punti iniziali e stime varie
% Per ciascun autovalore unico definiamo un punto iniziale vicino.
l0_candidates = [1.5,5.5,9.5];
num_candidates = length(l0_candidates);

% Preallocazione con zeri dei vettori per i risultati
found_eigs = zeros(num_candidates,1);
alg_mults_estimated = zeros(num_candidates,1);
geo_mults_estimated = zeros(num_candidates,1);

figure; hold on; grid on;

for i = 1:num_candidates
    l0 = l0_candidates(i);
    
    % Stima dell'autovalore e della molteplicità algebrica (con la funzione multalg)
    [l, m, flag] = multalg(A, l0, tol, it, maxit);
    found_eigs(i) = l;
    alg_mults_estimated(i) = m;
    
    % Stampa intermedia (UTILE X DEBUG)
    %if flag == 1
    %    fprintf('Punto iniziale: %g -> Autovalore: %g, Molteplicità algebrica stimata: %g\n', l0, l, m);
    %else
    %    fprintf('Punto iniziale: %g -> Metodo non converge.\n', l0);
    %end
    
    % Stima della molteplicità geometrica tramite la funzione multgeo
    k = multgeo(A, l, tol);
    geo_mults_estimated(i) = k;
    
    % Stampa intermedia (UTILE X DEBUG) 
    % fprintf('   Molteplicità geometrica stimata: %g\n', k);
    
    % Tracciamento della convergenza del metodo di Newton: f(z) = det(A - zI)
    z = l0;
    f_vals = zeros(1, it);
    for j = 1:it
        [f, g] = myobjective(z, A);
        f_vals(j) = f;
        z = z - g;
    end
    plot(1:it, f_vals, 'DisplayName', sprintf('l0 = %g', l0));
end

xlabel('Iterazione');
ylabel('f(z) = det(A - zI)');
title('Convergenza di f(z) per diversi punti iniziali');
legend('show');
hold off;

%% 6) Stampa finale dei risultati (I/T)
fprintf('Risultati finali:\n\n');
for i = 1:num_candidates
    fprintf('Punto Iniziale: %g, Autovalore (I/T): (%g/%g), M. Algebrica (I/T): (%g/%g), M. Geometrica (I/T): (%g/%g)\n', ...
        l0_candidates(i),unique_eigs(i) ,found_eigs(i), alg_mults_desired(i),alg_mults_estimated(i), geo_mults_desired(i),geo_mults_estimated(i));
end

%% 7) Verifica della diagonalizzabilità (funzione di cortesia)
diagonalizzabile = true;  % Inizializziamo come diagonalizzabile per poi fare l'effettivo controllo
for i = 1:num_candidates
    if alg_mults_estimated(i) ~= geo_mults_estimated(i)
        diagonalizzabile = false;  % La matrice non è diagonalizzabile
        break;  % Se una delle condizioni non è soddisfatta, fermiamo il ciclo
    end
end
fprintf('\n');
% Risultato della verifica
if diagonalizzabile
    disp('La matrice A è diagonalizzabile.');
else
    disp('La matrice A non è diagonalizzabile.');
end
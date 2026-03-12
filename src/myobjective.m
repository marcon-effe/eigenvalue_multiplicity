function [f, g] = myobjective(z, A)
    
    n = size(A, 1); % prendo il numero di righe della matrice
   
    B = A - z * eye(n); % costruzione della matrice
    
    [L, U, P] = lu(B);    % fattorizzazione LU con vettore di permutazione

    detU = prod(diag(U));   % calcolo il determinante di U da usare successivamente 
    
    detP = segno(P);    % richiamo la funzione segno(P), con la funzione definita
     
    f = detU / detP;    % f = det(B) = det(U) / det(P)
   
    Binv = U \ (L \ P);  % eseguo PB = LU, e trovo il valore di B invertita
   
    g = -1 / trace(Binv); % calcolo g secondola definizione
end
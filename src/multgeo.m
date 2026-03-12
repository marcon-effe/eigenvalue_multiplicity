function k = multgeo(A, l, toll)
    
    [n, m] = size(A);   % estraggo le dimensioni della matrice A
    if n ~= m
        error('A non rispetta i criteri richiesti');
    end

     % Verifica che l sia uno scalare numerico
    if ~isscalar(l) || ~isnumeric(l)
        error('L''autovalore non è uno scalare numerico.');
    end

    % Verifica che toll sia uno scalare numerico positivo
    if ~isscalar(toll) || ~isnumeric(toll) || toll <= 0
        error('La tolleranza non è scalare numerico positivo.');
    end

    % Calcola B = A - l*I
    B = A - (l * eye(n));

    % Fattorizzazione LU di B
    [~, U, ~] = lu(B);
    
    % Estrae i valori assoluti della diagonale di U
    %diagU = abs(diag(U));
    k = sum(abs(diag(U)) < toll);
    
end

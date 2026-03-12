function J = jordan(unique_eigs, alg_mults, geo_mults)

    % Per ogni autovalore, la molteplicità geometrica deve essere <= di quella algebrica
    if any(geo_mults > alg_mults)
        error('La molteplicità geometrica non può superare quella algebrica.');
    end
    
    % Calcoliamo la dimensione totale della matrice
    n = sum(alg_mults);

    % Prealloca una matrice n×n a 0 per ospitare i blocchi di Jordan.
    J = zeros(n);  
    
    % Indice per posizionare i blocchi di Jordan
    start_idx = 1;
    
    %Costruzione dei blocchi di Jordan per ogni autovalore
    for i = 1:length(unique_eigs)
        lambda_i = unique_eigs(i);
        a_i = alg_mults(i);  % molteplicità algebrica (dimensione dei blocchi)
        g_i = geo_mults(i);  % molteplicità geometrica (numero di blocchi)

        % Se la molteplicità geometrica è zero, salta questo autovalore.
        if g_i == 0
            continue;  
        end
        
        block_sizes = zeros(1, g_i);    % Inizializza un vettore di dimensione g_i a 0 contente le dimensione dei g_i blocchi.
        block_sizes(1) = a_i - g_i + 1; % Viene impostata la dimensione del primo blocco.
        block_sizes(2:end) = 1;         % I restanti blocchi di dimensione 1.
        
        % Costruiamo ciascun blocco di Jordan di dimensioni bs x bs e lo inseriamo in J
        for bs = block_sizes

            Jb = lambda_i*eye(bs) + diag(ones(bs-1,1),1); % Crea il blocco impostando sulla diagonale l'autovalore e nelle celle superiori 1.
          
            row_range = start_idx : (start_idx + bs - 1); % Identifica in quale posizione della matrice inserire il blocco.
            J(row_range, row_range) = Jb;
           
            start_idx = start_idx + bs; % Aggiornia l'indice di partenza per il blocco successivo
        end
    end
end
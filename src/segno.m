function detP = segno(P)

    [n, m] = size(P);
    if n ~= m
        error('La matrice P deve essere quadrata.');
    end

    swap = 0;  % contatore degli scambi

    for j = 1:n
        % Se l'elemento in posizione (j,j) non è 1, cerchiamo dove si trova l'unico 1 nella colonna j.
        if P(j, j) ~= 1
            k = find(P(:, j) == 1, 1);
            if isempty(k)
                error('Non ci sono 1 nella colonna %d', j);
            end
            
            if k ~= j   % se verifica la condizione non si trova nella posizione giusta
                temp = P(j, :);
                P(j, :) = P(k, :);
                P(k, :) = temp;
                swap = swap + 1;  % Incrementa il contatore degli scambi
            end
        end
    end

    detP = (-1)^swap;

end

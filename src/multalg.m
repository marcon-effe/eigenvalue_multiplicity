function [l, m, flag] = multalg(A, l0, toll, it, maxit)

    flag = 0;       % inizialmente fallimento

    % Esegui it iterazioni del Newton standard
    z = zeros(1, it+1);
    z(1) = l0;
    for k = 1:it
        [f, g] = myobjective(z(k), A);
        z(k+1) = z(k) - g;
        
        if abs(z(k+1) - z(k)) < toll || abs(g) < toll
            l = z(k+1);
            m = 1;
            flag = 1;
            return;
        end
    end

    % Calcolo dell'euristica per stimare la molteplicità
    d1 = abs(z(it+1) - z(it));
    d2 = abs(z(it) - z(it-1));
    if d2 == 0 || (d1/d2) >= 1
        m_guess = 2;
    else
        m_guess = round(1 / (1 - (d1/d2)));
        if m_guess < 2
            m_guess = 2;
        end
    end
    m = m_guess;
    
    % Utilizza l'ultimo iterato come punto di partenza per il Newton modificato
    z_current = z(it+1);
    totalCalls = 0;
    while totalCalls < 10 * maxit
        for k = 1 : maxit
            [f, g] = myobjective(z_current, A);
            totalCalls = totalCalls + 1;
            z_next = z_current - m * g;
            % Controllo sia sullo step che sul valore di f(z)
            if abs(z_next - z_current) < toll || abs(g) < toll       
                l = z_next;
                flag = 1;
                return;                
            end
            z_current = z_next;
        end
        m = m + 1;  % se non convergiamo, incrementa la molteplicità stimata e riprova
    end
    
    % Se non convergiamo
    l = z_current;
    flag = 0;
end
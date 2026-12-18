function u = viterbi_decode(y, trellis)
%   y       : ns*L LLR du canal (LLR > 0 <=> bit 0 plus probable)
%   u       : K = L - m bits estimes (les m bits de fermeture sont retires)
% Principe : on parcourt le treillis section par section en ne gardant, pour
% chaque etat, que le meilleur chemin qui y arrive (le survivant), puis on
% remonte les survivants depuis l'etat final 0.
ns = log2(trellis.numOutputSymbols);   % bits codes par section
S  = trellis.numStates;                % nombre d'etats (2^m)
L  = length(y) / ns;                   % nombre de sections du treillis
K  = L - log2(S);                      % nombre de bits d'information

% Sorties BPSK (bit 0 -> +1, bit 1 -> -1) de chaque branche
% Calculees une seule fois ;
x = zeros(2*S, ns);
for etat = 0:S-1
    for entree = 0:1
        sortie = oct2dec(trellis.outputs(etat+1, entree+1));
        x(2*etat + entree + 1, :) = 1 - 2*(dec2bin(sortie, ns) - '0');
    end
end

% metrique(s+1, l) : score du meilleur chemin arrivant dans l'etat s avant la section l.
metrique = -inf(S, L+1);               % -inf : etat pas encore atteignable
metrique(1, 1) = 0;                    % depart dans l'etat 0
etat_prec   = zeros(S, L);             % pour chaque etat et section : d'ou vient le survivant
entree_prec = zeros(S, L);             % ... et avec quel bit d'entree

%% Aller : calcul des metriques cumulees
for l = 1:L
    y_l = y((l-1)*ns+1 : l*ns); % les ns LLR recus pendant la section l
    for etat = 0:S-1
        for entree = 0:1
            % Addition : metrique du chemin + metrique de branche, ou la metrique de
            % branche est la correlation entre la sortie BPSK de la branche et les LLR
            candidat = metrique(etat+1, l) + x(2*etat + entree + 1, :) * y_l(:);
            suivant  = trellis.nextStates(etat+1, entree+1);
            % on ne garde que le meilleur chemin par etat
            if candidat > metrique(suivant+1, l+1)
                metrique(suivant+1, l+1)  = candidat;
                etat_prec(suivant+1, l)   = etat;
                entree_prec(suivant+1, l) = entree;
            end
        end
    end
end

%% Retour : le treillis est ferme
u = zeros(L, 1);
etat = 0;
for l = L:-1:1
    u(l) = entree_prec(etat+1, l);     % bit d'entree de la branche survivante
    etat = etat_prec(etat+1, l);       % on remonte dans l'etat precedent
end
u = u(1:K); % on retire les m bits de fermeture
end

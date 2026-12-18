function c = cc_encode(u, trellis)
%   u       : vecteur de K bits d'information
%   c       : mot de code de ns*L bits, L = K + m sections (fermeture comprise)
K  = length(u);
ns = log2(trellis.numOutputSymbols);   % bits de sortie par section
m  = log2(trellis.numStates);          % memoire du code
L  = K + m;                            % nombre de sections du treillis

% Bits de sortie de chaque branche, calcules une seule fois.
% Ligne 2*etat + entree + 1 ;
bits = dec2bin(oct2dec(reshape(trellis.outputs.', [], 1)), ns) - '0';

c = zeros(ns, L);   
etat = 0;           % l'encodeur part de l'etat 0
for l = 1:L
    if l <= K
        entree = u(l);  % bit d'information
    else
        % Fermeture : on choisit l'entree qui fait entrer un 0 dans le bit de
        % poids fort de l'etat suivant. Apres m sections, l'etat vaut 0.
        % (Pour un code recursif, ce bit n'est pas forcement 0.)
        entree = double(trellis.nextStates(etat+1, 1) >= 2^(m-1));
    end
    c(:, l) = bits(2*etat + entree + 1, :);         % ns bits de la branche
    etat = trellis.nextStates(etat+1, entree+1);    % transition
end
c = c(:);
end

close all
clear

% Nom du fichier de resultats sauve par main.m pour un code et un K donnes
fichier = @(nom, K) ['res_' regexprep(nom, '[^0-9A-Za-z+]', '_') '_K' num2str(K) '.mat'];

EbN0dB = -2:0.5:10;
EbN0   = 10.^(EbN0dB/10);
Pb_u   = qfunc(sqrt(2*EbN0));              % BPSK non codee

%% 2.4 : impact de la memoire (K = 1024)
figure(1)
semilogy(EbN0dB, Pb_u, 'k--', 'LineWidth', 1.5, 'DisplayName', 'BPSK non cod\''ee'); hold all
for nom = {'(2,3)', '(5,7)', '(13,15)', '(133,171)'}
    r = load(fichier(nom{1}, 1024));
    semilogy(r.EbN0dB, r.TEB, 'LineWidth', 1.5, 'DisplayName', ['$' r.nom '_8$']);
end
ylim([1e-6 1]); grid on; legend('Interpreter', 'latex')
xlabel('$E_b/N_0$ en dB', 'Interpreter', 'latex'); ylabel('TEB', 'Interpreter', 'latex')
title('Impact de la m\''emoire, $K = 1024$', 'Interpreter', 'latex')

%% 2.5 : recursif (tirets) / non recursif (trait plein), K = 1024
figure(2)
noms   = {'(5,7)', '(1,5/7)', '(13,15)', '(1,15/13)'};
styles = {'b-', 'b--', 'r-', 'r--'};
for i = 1:4
    r = load(fichier(noms{i}, 1024));
    subplot(1, 2, 1); semilogy(r.EbN0dB, r.TEB, styles{i}, 'LineWidth', 1.5, 'DisplayName', ['$' r.nom '_8$']); hold on
    subplot(1, 2, 2); semilogy(r.EbN0dB, r.TEP, styles{i}, 'LineWidth', 1.5, 'DisplayName', ['$' r.nom '_8$']); hold on
end
subplot(1, 2, 1); ylim([1e-6 1]); grid on; legend('Interpreter', 'latex'); ylabel('TEB'); xlabel('E_b/N_0 en dB')
subplot(1, 2, 2); ylim([1e-6 1]); grid on; legend('Interpreter', 'latex'); ylabel('TEP'); xlabel('E_b/N_0 en dB')

%% 3.1 : codes courts, K = 1024 (trait plein) et K = 64 (tirets)
figure(3)
noms = {'(2,3)', '(5,7)', '(13,15)', '(133,171)'};
coul = {'b', 'r', 'g', 'm'};
for i = 1:4
    r1 = load(fichier(noms{i}, 1024));
    r2 = load(fichier(noms{i}, 64));
    semilogy(r1.EbN0dB, r1.TEB, [coul{i} '-'],  'LineWidth', 1.5, 'DisplayName', ['$' noms{i} '_8$, $K=1024$']); hold on
    semilogy(r2.EbN0dB, r2.TEB, [coul{i} '--'], 'LineWidth', 1.5, 'DisplayName', ['$' noms{i} '_8$, $K=64$']);
end
ylim([1e-6 1]); grid on; legend('Interpreter', 'latex')
xlabel('$E_b/N_0$ en dB', 'Interpreter', 'latex'); ylabel('TEB', 'Interpreter', 'latex')

%% Distances libres (tableau de synthese de la partie 2.4)
treillis = {poly2trellis(2, [2 3]), poly2trellis(3, [5 7]), poly2trellis(4, [13 15]), poly2trellis(7, [133 171])};
for i = 1:4
    d = distspec(treillis{i}, 1);
    fprintf('%-10s : m = %d, dfree = %d\n', noms{i}, log2(treillis{i}.numStates), d.dfree);
end

%% 3.2 : codes expurges (K = 64)
% Spectres (4 premiers elements) donnes par distspec
d = distspec(poly2trellis(4, [13 17]), 4);  fprintf('\n(13,17)   : dfree = %d, spectre = %s\n', d.dfree, mat2str(d.event));
d = distspec(poly2trellis(7, [133 171]), 4); fprintf('(133,171) : dfree = %d, spectre = %s\n', d.dfree, mat2str(d.event));
% distspec refuse le code concatene CRC + (13,17) (code dit "catastrophique") :
% on compte directement ses mots de code de faible poids (fonction en bas du fichier).
figure(4)
noms     = {'(13,17)', 'CRC+(13,17)', '(133,171)'};
treillis = {poly2trellis(4, [13 17]), poly2trellis(8, [331 245]), poly2trellis(7, [133 171])};
coul     = {'b', 'r', 'g'};
for i = 1:3
    r = load(fichier(noms{i}, 64));
    A = spectre(treillis{i}, 64, 20);         % A(w+1) = nombre de mots de code de poids w
    w = find(A) - 1;
    fprintf('%-12s : dmin = %d, A_w = %s\n', noms{i}, w(1), mat2str(A(w(1:4)+1)));
    Pe = zeros(size(EbN0));                    % FER theorique, formule (1) du sujet
    for k = 1:length(w)
        Pe = Pe + A(w(k)+1) * qfunc(sqrt(2*w(k)*r.R*EbN0));
    end
    semilogy(r.EbN0dB, r.TEP, [coul{i} '-o'], 'LineWidth', 1.5, 'DisplayName', ['TEP simul\''e ' noms{i}]); hold on
    semilogy(EbN0dB, min(Pe, 1), [coul{i} ':'], 'LineWidth', 1.5, 'DisplayName', ['formule (1) ' noms{i}]);
end
ylim([1e-6 1]); xlim([-2 8]); grid on; legend('Interpreter', 'latex')
xlabel('$E_b/N_0$ en dB', 'Interpreter', 'latex'); ylabel('TEP', 'Interpreter', 'latex')

%% Fonction locale
function A = spectre(trellis, K, wmax)
% Nombre de mots de code de chaque poids w = 0..wmax pour le code en bloc
% obtenu en fermant le treillis (K bits d'information) : A(w+1).
% On compte les chemins du treillis partant de l'etat 0, selon leur poids,
% et on garde ceux qui reviennent dans l'etat 0 a la fin.
ns = log2(trellis.numOutputSymbols);
S  = trellis.numStates;
m  = log2(S);
nb = zeros(S, wmax+1);          % nb(s+1, w+1) : nombre de chemins arrivant en s avec le poids w
nb(1, 1) = 1;                   % depart : etat 0, poids 0
for l = 1:K+m
    nouveau = zeros(S, wmax+1);
    for s = 0:S-1
        for e = 0:1
            if l > K && trellis.nextStates(s+1, e+1) >= 2^(m-1)
                continue        % fermeture : seules les branches qui vident le registre
            end
            s2 = trellis.nextStates(s+1, e+1);
            w  = sum(dec2bin(oct2dec(trellis.outputs(s+1, e+1)), ns) - '0');  % poids de la branche
            nouveau(s2+1, 1+w:end) = nouveau(s2+1, 1+w:end) + nb(s+1, 1:end-w);
        end
    end
    nb = nouveau;
end
A = nb(1, :);
A(1) = 0;                       % on retire le mot de code nul
end

% Effective basis of the (CH6N3)2MnCl4 trimer case studies, built as in
% Section 3.2 of https://arxiv.org/abs/2609.16352: the common eigenstates
% of the isotropic exchange Hamiltonian and the total S_z, obtained by
% diagonalising the exchange Hamiltonian with a perturbative 1 mT Zeeman
% term, are selected either as the lowest state of every total S_z pro-
% jection (16 states, Table 1 of the paper) or as every state within
% 25 cm^-1 of the ground state (26 states, Table 2 of the paper).
% Equal-energy pairs at fixed projection are resolved by total spin.
% The unit spin-phonon matrix elements require the phase convention
% after Eq. (10): raising has positive coefficients (at least one
% until the highest weight), so each state can be phased by raising
% it to the top of its multiplet. Syntax:
%
%                [P,msz]=mn3_trimer_basis(spin_system,nstates)
%
% Parameters:
%
%    spin_system - Spinach spin system of the trimer, three E6 spins
%                  in zeeman-hilb formalism
%
%    nstates     - 16 or 26, the basis set of the paper to return
%
% Outputs:
%
%    P           - matrix with the basis states in columns, 216 x nstates
%
%    msz         - column of total S_z projections of the basis states
%
% ilya.kuprov@weizmann.ac.il

function [P,msz]=mn3_trimer_basis(spin_system,nstates)

% Check consistency
grumble(spin_system,nstates);

% Isotropic exchange Hamiltonian and the Zeeman operator per Tesla
I=hamiltonian(assume(spin_system,'labframe'));
Z=hamiltonian(assume(spin_system,'labframe','zeeman'));
H_exch=I-Z;

% Resolve total S_z in the exchange eigenbasis with a 1 mT Zeeman term
H=full(H_exch+1e-3*Z); [V,E]=eig((H+H')/2,'vector');
Sz=full(operator(spin_system,'Lz','E6'));
msz=round(2*real(diag(V'*Sz*V)))/2;

% Energies relative to the ground state, cm^-1
E=hz2icm((E-min(E))/(2*pi));

% Select the low-energy basis
if nstates==16

    % Keep the lowest state of each total S_z projection
    sel=zeros(16,1); proj=(-7.5:7.5)';
    for n=1:16
        idx=find(msz==proj(n)); [~,k]=min(E(idx)); sel(n)=idx(k);
    end

else

    % Keep all states within 25 cm^-1 of the ground state
    sel=find(E<25);

end
P=V(:,sel); msz=msz(sel);

% Resolve equal-energy, equal-projection pairs by S^2 (Table 2)
Sp=operator(spin_system,'L+','E6');
if nstates==26

    % At fixed projection S_-S_+ differs from S^2 by a scalar
    pairs=(diff(msz)==0)&(abs(diff(E(sel)))<size(H,1)*eps(max(E)));
    for k=find(pairs).'

        % Order the pair by increasing total spin
        idx=[k k+1]; raised=Sp*P(:,idx);
        [U,~]=eig(raised'*raised,'vector');
        P(:,idx)=P(:,idx)*U;

    end

end

% Transfer the highest-weight phase down each Condon-Shortley ladder
for n=1:size(P,2)

    % Raise to the top, including projections omitted from Table 1
    v=P(:,n);
    while round(norm(Sp*v))>0
        v=Sp*v; v=v/norm(v);
    end

    % Make the first largest component positive, allowing for round-off
    k=find(abs(v)>=max(abs(v))-sqrt(eps),1);
    P(:,n)=P(:,n)*conj(sign(v(k)));

end

end

% Consistency enforcement
function grumble(spin_system,nstates)
if ~strcmp(spin_system.bas.formalism,'zeeman-hilb')
    error('this function is only available in zeeman-hilb formalism.');
end
if ~isequal(spin_system.comp.isotopes,{'E6','E6','E6'})
    error('spin_system must contain three E6 spins.');
end
if (~isnumeric(nstates))||(~isscalar(nstates))||(~ismember(nstates,[16 26]))
    error('nstates must be 16 or 26.');
end
end


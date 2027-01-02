% Singlet-singlet RYDMR experiment with exponential recombination
% function (http://dx.doi.org/10.1080/00268979809483134). Syntax:
%
%            A=rydmr_exp(spin_system,parameters,H,R,K)
%
% H is the full Hamiltonian at 1 T (its commutation superoperator
% in Liouville space), including parameters.hzeeman. R and K are
% the relaxation and chemical kinetics superoperators, respectively.
%
% Parameters:
%
%    parameters.fields  -  row vector of field values, Tesla; the
%                          primary magnet field should be set to
%                          sys.magnet=1 for normalisation purposes
%
%    parameters.rates  -   row vector of singlet recombination
%                          rate constants, Hz
%
%    parameters.electrons - numbers identifying the two electrons
%                           in the isotope list, e.g. [1 2]
%
%    parameters.needs  -  must contain 'zeeman_op', this is an 
%                         instruction to the kernel to provide a
%                         separate Zeeman operator for field sweep 
%                         purposes
%
%    parameters.hzeeman - Zeeman part of H at 1 T, supplied by
%                         the context for the field sweep
%
% Outputs:
%
%       A - fractional singlet yields per prepared pair, independent
%           of initial concentration, with one row per rate and one
%           column per field
%
% Note: exponential recombination kinetics is built into this func-
%       tion, do not add another recombination loss in inter.chem.reactions.
%
% Note: in Hilbert space, R must be a multiple of the unit matrix
%       (this is what the kernel builds for damp relaxation); as in
%       Liouville space, the unit state component of the density
%       matrix is exempt from the damping.
%
% ilya.kuprov@weizmann.ac.il
% h.j.hogben@chem.ox.ac.uk
% peter.hore@chem.ox.ac.uk
%
% <https://spindynamics.org/wiki/index.php?title=rydmr_exp.m>

function answer=rydmr_exp(spin_system,parameters,H,R,K)

% Check consistency
grumble(spin_system,parameters,H,R,K);

% Isolate the Zeeman operator
Z=parameters.hzeeman; H=H-Z;

% Condition the yield on one pair in its own substance
pair=spin_system;
pair.chem.concs(:)=0;
pair.chem.concs(which_subst(pair,parameters.electrons))=1;
S=singlet(pair,parameters.electrons(1),parameters.electrons(2));
S=S/norm(S,'fro');

% Localise input arrays
rates=parameters.rates; fields=parameters.fields;

% Preallocate result arrays
N=numel(rates); M=numel(fields);
answer=zeros([N*M 1],'like',1i);

% Decide the formalism
switch spin_system.bas.formalism
    
    case {'sphten-liouv','zeeman-liouv'}

        % Compose Liouvillian
        L=H+1i*R+1i*K;

        % Merged parfor loop
        parfor nm=1:(N*M)
            
            % Extract indices
            [n,m]=ind2sub([N M],nm);
            
            % Assemble Liouvillian
            L_current=L+fields(m)*Z-1i*rates(n)*speye(size(L)); %#ok<PFBNS>
            
            % Compute RYDMR
            answer(nm)=rates(n)*evolution(spin_system,L_current,S,S,[],[],'total');
            
        end
        
    case {'zeeman-hilb'}
        
        % Exempt the local maximally mixed component from damping
        S_unit=trace(S)*unit_state(pair);

        % R damps both sides of the traceless component
        damp_rate=-2*R(1,1);

        % Merged parfor loop
        parfor nm=1:(N*M)
            
            % Extract indices
            [n,m]=ind2sub([N M],nm);
            
            % Assemble and tidy up Hamiltonian
            H_curr=H+fields(m)*Z; %#ok<PFBNS>
            H_curr=(H_curr+H_curr')/2;
            
            % Move the traceless component into the energy eigenbasis
            [V,E]=eig(full(H_curr),'vector'); S_eig=V'*(S-S_unit)*V;
            
            % Compute RYDMR by integrating each coherence to infinite time
            answer(nm)=sum(rates(n)*abs(S_eig).^2./(rates(n)+damp_rate+1i*(E-E.')),'all')+hdot(S,S_unit); %#ok<PFBNS>
            
        end
        
    otherwise
        
        % Complain and bomb out
        error('unknown formalism specification.');
        
end

% Return the answer
answer=reshape(real(answer),N,M);
    
end

% Consistency enforcement
function grumble(spin_system,parameters,H,R,K)
if (~isnumeric(H))||(~isnumeric(R))||(~isnumeric(K))||...
   (~ismatrix(H))||(~ismatrix(R))||(~ismatrix(K))
    error('H, R and K arguments must be matrices.');
end
if (~all(size(H)==size(R)))||(~all(size(R)==size(K)))
    error('H, R and K matrices must have the same dimension.');
end
if strcmp(spin_system.bas.formalism,'zeeman-hilb')&&(nnz(R-R(1,1)*speye(size(R)))>0)
    error('in Hilbert space, R must be a multiple of the unit matrix.');
end
if spin_system.inter.magnet~=1
    error('unit magnet specification (sys.magnet=1) is required for field sweep experiments.');
end
if ~isfield(parameters,'needs')
    error('parameters.needs must be specified.');
end
if (~iscell(parameters.needs))||any(~cellfun(@ischar,parameters.needs))
    error('parameters.needs must be a cell array of character strings.');
end
if ~ismember('zeeman_op',parameters.needs)
    error('this function requires a separate Zeeman operator, add ''zeeman_op'' to parameters.needs'); 
end
if ~isfield(parameters,'fields')
    error('magnetic field values must be supplied in parameters.fields variable.');
end
if (~isnumeric(parameters.fields))||(~isreal(parameters.fields))
    error('parameters.fields must be a vector of real numbers.');
end
if ~isfield(parameters,'rates')
    error('singlet recombination rates must be supplied in parameters.rates variable.');
end
if (~isnumeric(parameters.rates))||(~isreal(parameters.rates))||...
   any(parameters.rates<=0)
    error('parameters.rates must be a vector of positive real numbers.');
end
if ~isfield(parameters,'electrons')
    error('electrons must be identified in parameters.electrons variable.');
end
if (~isnumeric(parameters.electrons))||(~isreal(parameters.electrons))||...
   any(parameters.electrons<1)||(numel(parameters.electrons)~=2)||...
   any(mod(parameters.electrons,1)~=0)
    error('parameters.electrons must contain two positive integers.');
end
if any(parameters.electrons>spin_system.comp.nspins)
    error('an electron number supplied is greater than the number of spins in the system.');
end
if any(cellfun(@(x)x(1),spin_system.comp.isotopes(parameters.electrons))~='E')
    error('a spin appearing on parameters.electrons is not an electron.');
end
end

% A common mistake that people make when trying to design something
% completely foolproof is to underestimate the ingenuity of complete
% fools.
%
% Douglas Adams


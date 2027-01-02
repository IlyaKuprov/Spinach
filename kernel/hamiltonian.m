% Hamiltonian operator or superoperator and its rotational decomposi-
% tion. Large operator construction tasks are parallelised. Syntax:
%
%             [I,Q]=hamiltonian(spin_system,operator_type)
%
% Parameters: 
%
%    in Liouville space, operator_type can be set to
%                      
%          'left' - produces left side product superoperator
%
%         'right' - produces right side product superoperator
%
%          'comm' - produces commutation superoperator (default)
%
%         'acomm' - produces anticommutation superoperator
%
%    in Hilbert space this parameter is ignored.
%
% Outputs:
%
%     I   - rotationally invariant part of the Hamiltonian
%
%     Q   - irreducible components of the anisotropic part,
%           use orientation.m to get the full Hamiltonian
%           at each specific orientation
%
% Note: the code has a few rather eccentric blocks that bring the
%       memory footprint to the absolute minimum and work around
%       the sparse matrix addition efficiency problem.
%
% Note: exact Hilbert spaces with product dimension at or below
%       tols.small_matrix construct their component operators on the
%       caller, without worker dispatch.
%
% Note: bosonic mode terms declared in inter.modes are added to the
%       invariant part I at their input orientation; the Q part and
%       the orientation machinery refer to the spin subsystem only,
%       for which rotations are well-defined. Laboratory-frame mode
%       energies include the declared carrier plus the detuning.
%
% ilya.kuprov@weizmann.ac.il
% ledwards@cbs.mpg.de
% hannah.hogben@chem.ox.ac.uk
% d.savostyanov@soton.ac.uk
%
% <https://spindynamics.org/wiki/index.php?title=hamiltonian.m>

function [I,Q]=hamiltonian(spin_system,operator_type)

% Set the default for the type
if ~exist('operator_type','var'), operator_type='comm'; end

% Check consistency
grumble(spin_system,operator_type);

% Decide if the Q part is required
build_aniso=(nargout>1);

% Inform the user
report(spin_system,'building Hamiltonian descriptor...');

% Preallocate spin number tables
nL=zeros(spin_system.comp.nspins,8);
nS=zeros(spin_system.comp.nspins,8);

% Preallocate operator specifications
opL(1:spin_system.comp.nspins,1:8)={'E'};
opS(1:spin_system.comp.nspins,1:8)={'E'};

% Preallocate isotropic Hamiltonian coefficients
isotropic=zeros(spin_system.comp.nspins,8);

% Preallocate spherical tensor coefficients
ist_coeff{1}=zeros([spin_system.comp.nspins 8 3],'like',1i); % Rank 1 [+1, 0, -1]
ist_coeff{2}=zeros([spin_system.comp.nspins 8 5],'like',1i); % Rank 2 [+2, +1, 0, -1, -2]

% Preallocate irreducible components
irr_comp{1}=zeros([spin_system.comp.nspins 8 3],'like',1i);  % Rank 1 [+1, 0, -1]
irr_comp{2}=zeros([spin_system.comp.nspins 8 5],'like',1i);  % Rank 2 [+2, +1, 0, -1, -2]

% Process Zeeman interactions and NQI
pairs=spin_system.inter.coupling.matrix;
keys=reshape(cell2mat(pairs(:,1:2)),[],2);
diagonal=find(keys(:,1)==keys(:,2));
self=zeros(spin_system.comp.nspins,1);
self(keys(diagonal,1))=diagonal;
for n=1:spin_system.comp.nspins
    
    % Write the isotropic Zeeman part
    switch spin_system.inter.zeeman.strength{n}
        
        case 'full'
            
            % Keep the carrier frequency
            zeeman_iso=trace(spin_system.inter.zeeman.matrix{n})/3;
            
            % Update the Hamiltonian
            if abs(zeeman_iso)>spin_system.tols.liouv_zero
                
                % Inform the user
                report(spin_system,['complete isotropic Zeeman interaction for spin ' num2str(n) '...']);
                report(spin_system,['           (Lz) x ' num2str(zeeman_iso/(2*pi)) ' Hz']);
                
                % Update the Hamiltonian descriptor
                nL(n,2)=n; opL(n,2)={'Lz'}; isotropic(n,2)=zeeman_iso;
                
            end
            
        case 'secular'
            
            % Subtract the carrier frequency
            zeeman_iso=trace(spin_system.inter.zeeman.matrix{n})/3-...
                             spin_system.inter.basefrqs(n);
            
            % Update the Hamiltonian
            if abs(zeeman_iso)>spin_system.tols.liouv_zero
                
                % Inform the user
                report(spin_system,['offset isotropic Zeeman interaction for spin ' num2str(n) '...']);
                report(spin_system,['           (Lz) x ' num2str(zeeman_iso/(2*pi)) ' Hz']);
                
                % Update the Hamiltonian descriptor
                nL(n,2)=n; opL(n,2)={'Lz'}; isotropic(n,2)=zeeman_iso;
                
            end
            
        case 'ignore'
            
            % Inform the user
            report(spin_system,['isotropic Zeeman interaction ignored for spin ' num2str(n) '.']);
            
        otherwise
            
            % Bomb out with unexpected strength parameters
            error(['unknown strength specification for the Zeeman interaction of spin ' num2str(nL)]);
            
    end
    
    % Process anisotropic Zeeman and NQI if required
    if build_aniso
        
        % Get spherical tensor components for Zeeman interactions
        [~,lam_zeeman,phi_zeeman]=mat2sphten(spin_system.inter.zeeman.matrix{n});
        
        % Only process significant Zeeman anisotropies
        if (norm(lam_zeeman,2)>spin_system.tols.liouv_zero)||...
           (norm(phi_zeeman,2)>spin_system.tols.liouv_zero)
            
            % Store coefficients
            for k=1:3
                irr_comp{1}(n,k,:)=lam_zeeman;
                irr_comp{2}(n,k,:)=phi_zeeman;
            end
            
            % Write irreducible spherical tensors
            switch spin_system.inter.zeeman.strength{n}
                
                case 'full'
                    
                    % Inform the user
                    report(spin_system,['complete anisotropic Zeeman interaction for spin ' num2str(n) '...']);
                    if norm(lam_zeeman,2)>spin_system.tols.liouv_zero
                        report(spin_system,['  T[1,+1]:      -0.5*(Lp) x ' num2str(lam_zeeman(1)/(2*pi))   ' Hz']);
                        report(spin_system,['  T[1,-1]:      -0.5*(Lm) x ' num2str(lam_zeeman(3)/(2*pi))   ' Hz']);
                    end
                    if norm(phi_zeeman,2)>spin_system.tols.liouv_zero
                        report(spin_system,['  T[2,+1]:      -0.5*(Lp) x ' num2str(phi_zeeman(2)/(2*pi))   ' Hz']);
                        report(spin_system,['  T[2, 0]: sqrt(2/3)*(Lz) x ' num2str(phi_zeeman(3)/(2*pi))   ' Hz']);
                        report(spin_system,['  T[2,-1]:       0.5*(Lm) x ' num2str(phi_zeeman(4)/(2*pi))   ' Hz']);
                    end
                    
                    % Prepare spherical tensor descriptors
                    nL(n,1)=n; opL(n,1)={'L+'}; ist_coeff{1}(n,1,1)=-0.5; ist_coeff{2}(n,1,2)=-0.5;
                    nL(n,2)=n; opL(n,2)={'Lz'};                           ist_coeff{2}(n,2,3)=sqrt(2/3);
                    nL(n,3)=n; opL(n,3)={'L-'}; ist_coeff{1}(n,3,3)=-0.5; ist_coeff{2}(n,3,4)=+0.5;
                    
                case 'secular'
                    
                    % Inform the user
                    report(spin_system,['Z part of the anisotropic Zeeman interaction for spin ' num2str(n) '...']);
                    report(spin_system,['  T[2, 0]: sqrt(2/3)*(Lz) x ' num2str(phi_zeeman(3)/(2*pi)) ' Hz']);
                    
                    % Prepare spherical tensor descriptors
                    nL(n,2)=n; opL(n,2)={'Lz'};                           ist_coeff{2}(n,2,3)=sqrt(2/3);
                    
                case 'ignore'
                    
                    % Inform the user
                    report(spin_system,['anisotropic Zeeman interaction ignored for spin ' num2str(n) '.']);
                    
                otherwise
                    
                    % Bomb out with unexpected strength parameters
                    error(['unknown Zeeman interaction strength specification for spin ' num2str(n) '.']);
                    
            end
            
        end
        
        % Process quadrupolar interactions
        if self(n)&&(norm(pairs{self(n),3},2)>2*pi*spin_system.tols.inter_cutoff)
            
            % Get spherical tensor components for NQIs
            [iso_quad,lam_quad,phi_quad]=mat2sphten(pairs{self(n),3});
            
            % Catch disallowed components
            if (norm(iso_quad,2)>1e-6*norm(phi_quad,2))||...
               (norm(lam_quad,2)>1e-6*norm(phi_quad,2))
                error('quadratic couplings must be traceless and symmetric.');
            end
            
            % Store coefficients
            for k=4:8
                irr_comp{1}(n,k,:)=[0 0 0];
                irr_comp{2}(n,k,:)=phi_quad;
            end
            
            % Process the coupling
            switch spin_system.inter.coupling.strength{self(n),3}
                
                case 'strong'
                    
                    % Inform the user
                    report(spin_system,['complete quadratic coupling for spin ' num2str(n) '...']);
                    report(spin_system,['           T(2,+2) x ' num2str(phi_quad(1)/(2*pi),'%+0.5e') ' Hz']);
                    report(spin_system,['           T(2,+1) x ' num2str(phi_quad(2)/(2*pi),'%+0.5e') ' Hz']);
                    report(spin_system,['           T(2, 0) x ' num2str(phi_quad(3)/(2*pi),'%+0.5e') ' Hz']);
                    report(spin_system,['           T(2,-1) x ' num2str(phi_quad(4)/(2*pi),'%+0.5e') ' Hz']);
                    report(spin_system,['           T(2,-2) x ' num2str(phi_quad(5)/(2*pi),'%+0.5e') ' Hz']);
                    
                    % Prepare spherical tensor descriptors
                    nL(n,4)=n; opL(n,4)={'T2,+2'}; ist_coeff{2}(n,4,1)=1;
                    nL(n,5)=n; opL(n,5)={'T2,+1'}; ist_coeff{2}(n,5,2)=1;
                    nL(n,6)=n; opL(n,6)={'T2,0'};  ist_coeff{2}(n,6,3)=1;
                    nL(n,7)=n; opL(n,7)={'T2,-1'}; ist_coeff{2}(n,7,4)=1;
                    nL(n,8)=n; opL(n,8)={'T2,-2'}; ist_coeff{2}(n,8,5)=1;
                    
                case 'secular'
                    
                    % Inform the user
                    report(spin_system,['secular part of the quadratic coupling for spin ' num2str(n) '...']);
                    report(spin_system,['           T(2, 0) x ' num2str(phi_quad(3)/(2*pi),'%+0.5e') ' Hz']);
                    
                    % Prepare spherical tensor descriptors
                    nL(n,6)=n; opL(n,6)={'T2,0'}; ist_coeff{2}(n,6,3)=1;
                    
                case 'ignore'
                    
                    % Inform the user
                    report(spin_system,['quadratic coupling ignored for spin ' num2str(n) '.']);
                    
                otherwise
                    
                    % Bomb out with unexpected strength parameters
                    error(['unknown strength specification for the quadratic coupling of spin ' num2str(n)]);
                    
            end
            
        end
        
    end
    
end

% Pack single-spin descriptor table
D1=table(reshape(nL, [8*spin_system.comp.nspins 1]),...
         reshape(nS, [8*spin_system.comp.nspins 1]),...
         reshape(opL,[8*spin_system.comp.nspins 1]),...
         reshape(opS,[8*spin_system.comp.nspins 1]),...
         reshape(isotropic,[8*spin_system.comp.nspins 1]),...
         [reshape(ist_coeff{1},[8*spin_system.comp.nspins 3])...
          reshape(ist_coeff{2},[8*spin_system.comp.nspins 5])],...
         [reshape(irr_comp{1}, [8*spin_system.comp.nspins 3])...
          reshape(irr_comp{2}, [8*spin_system.comp.nspins 5])],...
         'VariableNames',{'nL','nS','opL','opS','isotropic',...
                          'ist_coeff','irr_comp'});

% Kill insignificant rows
mask_a=(abs(D1.isotropic)       <spin_system.tols.liouv_zero);
mask_b=(sum(abs(D1.irr_comp),2) <spin_system.tols.liouv_zero);
mask_c=(sum(abs(D1.ist_coeff),2)<spin_system.tols.liouv_zero);
D1(mask_a&(mask_b|mask_c),:)=[];

% Tightest possible variable clean-up
clear('nL','nS','opL','opS','isotropic','ist_coeff','irr_comp',...
      'mask_a','mask_b','mask_c','zeeman_iso','n');

% Discover significant coupling tensors and build interacting pair list
active=find((keys(:,1)~=keys(:,2))&(cellfun(@(x)norm(x,2),pairs(:,3))>2*pi*spin_system.tols.inter_cutoff));
pair_list=keys(active,:);

% Preallocate spin indices
nL=zeros(size(pair_list,1),3,3);
nS=zeros(size(pair_list,1),3,3);

% Preallocate operator specifications
opL(1:size(pair_list,1),1:3,1:3)={'E'};
opS(1:size(pair_list,1),1:3,1:3)={'E'};

% Preallocate isotropic Hamiltonian coefficients
isotropic=zeros([size(pair_list,1) 3 3],'like',1i);

% Preallocate spherical tensor coefficients
ist_coeff{1}=zeros(size(pair_list,1),3,3,3);
ist_coeff{2}=zeros(size(pair_list,1),3,3,5);

% Preallocate ireducible components
irr_comp{1}=zeros(size(pair_list,1),3,3,3);
irr_comp{2}=zeros(size(pair_list,1),3,3,5);

% Loop over the pair list
for n=1:size(pair_list,1)
    
    % Extract spin numbers
    L=pair_list(n,1); S=pair_list(n,2);
    
    % Get the isotropic coupling constant
    coupling_iso=trace(pairs{active(n),3})/3;
    
    % Filter out small isotropic parts
    if abs(coupling_iso)>2*pi*spin_system.tols.inter_cutoff
        
        % Process the coupling
        switch spin_system.inter.coupling.strength{active(n),3}
            
            case {'strong','secular'}
                
                % Inform the user
                report(spin_system,['complete isotropic coupling for spins ' num2str(L) ',' num2str(S) '...']);
                report(spin_system,['           (LxSx+LySy+LzSz) x ' num2str(coupling_iso/(2*pi)) ' Hz']);
                
                % Update the Hamiltonian descriptor
                nL(n,2,2)=L; nS(n,2,2)=S; opL(n,2,2)={'Lz'}; opS(n,2,2)={'Lz'}; isotropic(n,2,2)=coupling_iso;
                nL(n,1,3)=L; nS(n,1,3)=S; opL(n,1,3)={'L+'}; opS(n,1,3)={'L-'}; isotropic(n,1,3)=coupling_iso/2;
                nL(n,3,1)=L; nS(n,3,1)=S; opL(n,3,1)={'L-'}; opS(n,3,1)={'L+'}; isotropic(n,3,1)=coupling_iso/2;
                
            case {'z*','*z','zz'}
                
                % Inform the user
                report(spin_system,['(z,z) part of the isotropic coupling for spins ' num2str(L) ',' num2str(S) '...']);
                report(spin_system,['           (LzSz) x ' num2str(coupling_iso/(2*pi)) ' Hz']);
                
                % Update the Hamiltonian descriptor
                nL(n,2,2)=L; nS(n,2,2)=S; opL(n,2,2)={'Lz'}; opS(n,2,2)={'Lz'}; isotropic(n,2,2)=coupling_iso;
                
            case {'ignore','z+','z-','+z','-z','T(L,+1)','T(L,-1)'}
                
                % Inform the user
                report(spin_system,['isotropic coupling ignored for spins ' num2str(L) ',' num2str(S) '.']);
                
            otherwise
                
                % Bomb out with unexpected strength parameters
                error(['unknown strength specification for the bilinear coupling between spins ' num2str(L) ' and ' num2str(S)]);
                
        end
        
    end
    
    % Process anisotropic part if required
    if build_aniso
        
        % Get spherical tensor components
        [~,lam_coupling,phi_coupling]=mat2sphten(pairs{active(n),3});
        
        % Only process significant interaction anisotropies
        if (norm(lam_coupling,2)>spin_system.tols.liouv_zero)||...
           (norm(phi_coupling,2)>spin_system.tols.liouv_zero)
        
            % Store coefficients
            for k=1:3
                for m=1:3
                    irr_comp{1}(n,k,m,:)=lam_coupling;
                    irr_comp{2}(n,k,m,:)=phi_coupling;
                end
            end
            
            % Write irreducible spherical tensors
            switch spin_system.inter.coupling.strength{active(n),3}
                
                case 'strong'
                    
                    % Inform the user
                    report(spin_system,['complete anisotropic coupling for spins ' num2str(L) ',' num2str(S) '...']);
                    if norm(lam_coupling,2)>spin_system.tols.liouv_zero
                        report(spin_system,['  T[1,+1]:                  -0.5*(LpSz-LzSp) x ' num2str(lam_coupling(1)/(2*pi),'%+0.5e') ' Hz']);
                        report(spin_system,['  T[1, 0]:            -sqrt(1/8)*(LpSm-LmSp) x ' num2str(lam_coupling(2)/(2*pi),'%+0.5e') ' Hz']);
                        report(spin_system,['  T[1,-1]:                  -0.5*(LmSz-LzSm) x ' num2str(lam_coupling(3)/(2*pi),'%+0.5e') ' Hz']);
                    end
                    if norm(phi_coupling,2)>spin_system.tols.liouv_zero

                        % Report the five rank-two coupling components
                        report(spin_system,['  T[2,+2]:                        0.5*(LpSp) x ' num2str(phi_coupling(1)/(2*pi),'%+0.5e') ' Hz']);
                        report(spin_system,['  T[2,+1]:                  -0.5*(LzSp+LpSz) x ' num2str(phi_coupling(2)/(2*pi),'%+0.5e') ' Hz']);
                        report(spin_system,['  T[2, 0]: sqrt(2/3)*(LzSz-0.25*(LpSm+LmSp)) x ' num2str(phi_coupling(3)/(2*pi),'%+0.5e') ' Hz']);
                        report(spin_system,['  T[2,-1]:                   0.5*(LzSm+LmSz) x ' num2str(phi_coupling(4)/(2*pi),'%+0.5e') ' Hz']);
                        report(spin_system,['  T[2,-2]:                        0.5*(LmSm) x ' num2str(phi_coupling(5)/(2*pi),'%+0.5e') ' Hz']);

                    end
                    
                    % Prepare spherical tensor descriptors
                    nL(n,2,2)=L; nS(n,2,2)=S; opL(n,2,2)={'Lz'}; opS(n,2,2)={'Lz'};                                   ist_coeff{2}(n,2,2,3)=+sqrt(2/3);
                    nL(n,1,3)=L; nS(n,1,3)=S; opL(n,1,3)={'L+'}; opS(n,1,3)={'L-'}; ist_coeff{1}(n,1,3,2)=-sqrt(1/8); ist_coeff{2}(n,1,3,3)=-sqrt(2/3)/4;
                    nL(n,3,1)=L; nS(n,3,1)=S; opL(n,3,1)={'L-'}; opS(n,3,1)={'L+'}; ist_coeff{1}(n,3,1,2)=+sqrt(1/8); ist_coeff{2}(n,3,1,3)=-sqrt(2/3)/4;
                    nL(n,2,1)=L; nS(n,2,1)=S; opL(n,2,1)={'Lz'}; opS(n,2,1)={'L+'}; ist_coeff{1}(n,2,1,1)=+1/2;       ist_coeff{2}(n,2,1,2)=-1/2;
                    nL(n,1,2)=L; nS(n,1,2)=S; opL(n,1,2)={'L+'}; opS(n,1,2)={'Lz'}; ist_coeff{1}(n,1,2,1)=-1/2;       ist_coeff{2}(n,1,2,2)=-1/2;
                    nL(n,2,3)=L; nS(n,2,3)=S; opL(n,2,3)={'Lz'}; opS(n,2,3)={'L-'}; ist_coeff{1}(n,2,3,3)=+1/2;       ist_coeff{2}(n,2,3,4)=+1/2;
                    nL(n,3,2)=L; nS(n,3,2)=S; opL(n,3,2)={'L-'}; opS(n,3,2)={'Lz'}; ist_coeff{1}(n,3,2,3)=-1/2;       ist_coeff{2}(n,3,2,4)=+1/2;
                    nL(n,1,1)=L; nS(n,1,1)=S; opL(n,1,1)={'L+'}; opS(n,1,1)={'L+'};                                   ist_coeff{2}(n,1,1,1)=+1/2;
                    nL(n,3,3)=L; nS(n,3,3)=S; opL(n,3,3)={'L-'}; opS(n,3,3)={'L-'};                                   ist_coeff{2}(n,3,3,5)=+1/2;
                    
                case 'z*'
                    
                    % Inform the user
                    report(spin_system,['(z,*) part of the anisotropic coupling for spins ' num2str(L) ',' num2str(S) '...']);
                    if norm(lam_coupling,2)>spin_system.tols.liouv_zero
                        report(spin_system,['  T[1,+1]:                0.5*(LzSp) x ' num2str(lam_coupling(1)/(2*pi),'%+0.5e') ' Hz']);
                        report(spin_system,['  T[1,-1]:                0.5*(LzSm) x ' num2str(lam_coupling(3)/(2*pi),'%+0.5e') ' Hz']);
                    end
                    if norm(phi_coupling,2)>spin_system.tols.liouv_zero
                        report(spin_system,['  T[2,+1]:               -0.5*(LzSp) x ' num2str(phi_coupling(2)/(2*pi),'%+0.5e') ' Hz']);
                        report(spin_system,['  T[2, 0]:          sqrt(2/3)*(LzSz) x ' num2str(phi_coupling(3)/(2*pi),'%+0.5e') ' Hz']);
                        report(spin_system,['  T[2,-1]:                0.5*(LzSm) x ' num2str(phi_coupling(4)/(2*pi),'%+0.5e') ' Hz']);
                    end
                    
                    % Prepare spherical tensor descriptors
                    nL(n,2,2)=L; nS(n,2,2)=S; opL(n,2,2)={'Lz'}; opS(n,2,2)={'Lz'};                                   ist_coeff{2}(n,2,2,3)=+sqrt(2/3);
                    nL(n,2,1)=L; nS(n,2,1)=S; opL(n,2,1)={'Lz'}; opS(n,2,1)={'L+'}; ist_coeff{1}(n,2,1,1)=+1/2;       ist_coeff{2}(n,2,1,2)=-1/2;
                    nL(n,2,3)=L; nS(n,2,3)=S; opL(n,2,3)={'Lz'}; opS(n,2,3)={'L-'}; ist_coeff{1}(n,2,3,3)=+1/2;       ist_coeff{2}(n,2,3,4)=+1/2;
                    
                case '*z'
                    
                    % Inform the user
                    report(spin_system,['(*,z) part of the anisotropic coupling for spins ' num2str(L) ',' num2str(S) '...']);
                    if norm(lam_coupling,2)>spin_system.tols.liouv_zero
                        report(spin_system,['  T[1,+1]:               -0.5*(LpSz) x ' num2str(lam_coupling(1)/(2*pi),'%+0.5e') ' Hz']);
                        report(spin_system,['  T[1,-1]:               -0.5*(LmSz) x ' num2str(lam_coupling(3)/(2*pi),'%+0.5e') ' Hz']);
                    end
                    if norm(phi_coupling,2)>spin_system.tols.liouv_zero
                        report(spin_system,['  T[2,+1]:               -0.5*(LpSz) x ' num2str(phi_coupling(2)/(2*pi),'%+0.5e') ' Hz']);
                        report(spin_system,['  T[2, 0]:          sqrt(2/3)*(LzSz) x ' num2str(phi_coupling(3)/(2*pi),'%+0.5e') ' Hz']);
                        report(spin_system,['  T[2,-1]:                0.5*(LmSz) x ' num2str(phi_coupling(4)/(2*pi),'%+0.5e') ' Hz']);
                    end
                    
                    % Prepare spherical tensor descriptors
                    nL(n,2,2)=L; nS(n,2,2)=S; opL(n,2,2)={'Lz'}; opS(n,2,2)={'Lz'};                                   ist_coeff{2}(n,2,2,3)=+sqrt(2/3);
                    nL(n,1,2)=L; nS(n,1,2)=S; opL(n,1,2)={'L+'}; opS(n,1,2)={'Lz'}; ist_coeff{1}(n,1,2,1)=-1/2;       ist_coeff{2}(n,1,2,2)=-1/2;
                    nL(n,3,2)=L; nS(n,3,2)=S; opL(n,3,2)={'L-'}; opS(n,3,2)={'Lz'}; ist_coeff{1}(n,3,2,3)=-1/2;       ist_coeff{2}(n,3,2,4)=+1/2;
                    
                case 'secular'
                    
                    % Inform the user
                    report(spin_system,['secular part of the anisotropic coupling for spins ' num2str(L) ',' num2str(S) '...']);
                    if norm(lam_coupling,2)>spin_system.tols.liouv_zero
                        report(spin_system,['  T[1, 0]:            -sqrt(1/8)*(LpSm-LmSp) x ' num2str(lam_coupling(2)/(2*pi),'%+0.5e') ' Hz']);
                    end
                    if norm(phi_coupling,2)>spin_system.tols.liouv_zero
                        report(spin_system,['  T[2, 0]: sqrt(2/3)*(LzSz-0.25*(LpSm+LmSp)) x ' num2str(phi_coupling(3)/(2*pi),'%+0.5e') ' Hz']);
                    end
                    
                    % Prepare spherical tensor descriptors
                    nL(n,2,2)=L; nS(n,2,2)=S; opL(n,2,2)={'Lz'}; opS(n,2,2)={'Lz'};                                   ist_coeff{2}(n,2,2,3)=+sqrt(2/3);
                    nL(n,1,3)=L; nS(n,1,3)=S; opL(n,1,3)={'L+'}; opS(n,1,3)={'L-'}; ist_coeff{1}(n,1,3,2)=-sqrt(1/8); ist_coeff{2}(n,1,3,3)=-sqrt(2/3)/4;
                    nL(n,3,1)=L; nS(n,3,1)=S; opL(n,3,1)={'L-'}; opS(n,3,1)={'L+'}; ist_coeff{1}(n,3,1,2)=+sqrt(1/8); ist_coeff{2}(n,3,1,3)=-sqrt(2/3)/4;
                    
                case 'zz'
                    
                    % Inform the user
                    report(spin_system,['(z,z) part of the anisotropic coupling for spins ' num2str(L) ',' num2str(S) '...']);
                    if norm(phi_coupling,2)>spin_system.tols.liouv_zero
                        report(spin_system,['  T[2, 0]:          sqrt(2/3)*(LzSz) x ' num2str(phi_coupling(3)/(2*pi),'%+0.5e') ' Hz']);
                    end
                    
                    % Prepare spherical tensor descriptors
                    nL(n,2,2)=L; nS(n,2,2)=S; opL(n,2,2)={'Lz'}; opS(n,2,2)={'Lz'};                                   ist_coeff{2}(n,2,2,3)=+sqrt(2/3);
                    
                case 'z+'
                    
                    % Inform the user
                    report(spin_system,['(z,+) part of the anisotropic coupling for spins ' num2str(L) ',' num2str(S) '...']);
                    if norm(lam_coupling,2)>spin_system.tols.liouv_zero
                        report(spin_system,['  T[1,+1]:          0.5*(LzSp) x ' num2str(lam_coupling(1)/(2*pi),'%+0.5e') ' Hz']);
                    end
                    if norm(phi_coupling,2)>spin_system.tols.liouv_zero
                        report(spin_system,['  T[2,+1]:         -0.5*(LzSp) x ' num2str(phi_coupling(2)/(2*pi),'%+0.5e') ' Hz']);
                    end
                    
                    % Prepare spherical tensor descriptors
                    nL(n,2,1)=L; nS(n,2,1)=S; opL(n,2,1)={'Lz'}; opS(n,2,1)={'L+'}; ist_coeff{1}(n,2,1,1)=+1/2;       ist_coeff{2}(n,2,1,2)=-1/2;
                    
                case '+z'
                    
                    % Inform the user
                    report(spin_system,['(+,z) part of the anisotropic coupling for spins ' num2str(L) ',' num2str(S) '...']);
                    if norm(lam_coupling,2)>spin_system.tols.liouv_zero
                        report(spin_system,['  T[1,+1]:         -0.5*(LpSz) x ' num2str(lam_coupling(1)/(2*pi),'%+0.5e') ' Hz']);
                    end
                    if norm(phi_coupling,2)>spin_system.tols.liouv_zero
                        report(spin_system,['  T[2,+1]:         -0.5*(LpSz) x ' num2str(phi_coupling(2)/(2*pi),'%+0.5e') ' Hz']);
                    end
                    
                    % Prepare spherical tensor descriptors
                    nL(n,1,2)=L; nS(n,1,2)=S; opL(n,1,2)={'L+'}; opS(n,1,2)={'Lz'}; ist_coeff{1}(n,1,2,1)=-1/2;       ist_coeff{2}(n,1,2,2)=-1/2;
                    
                case 'T(L,+1)'
                    
                    % Inform the user
                    report(spin_system,['T(L,+1) part of the anisotropic coupling for spins ' num2str(L) ',' num2str(S) '...']);
                    if norm(lam_coupling,2)>spin_system.tols.liouv_zero
                        report(spin_system,['  T[1,+1]:    -0.5*(LpSz-LzSp) x ' num2str(lam_coupling(1)/(2*pi),'%+0.5e') ' Hz']);
                    end
                    if norm(phi_coupling,2)>spin_system.tols.liouv_zero
                        report(spin_system,['  T[2,+1]:    -0.5*(LpSz+LzSp) x ' num2str(phi_coupling(2)/(2*pi),'%+0.5e') ' Hz']);
                    end
                    
                    % Prepare spherical tensor descriptors
                    nL(n,2,1)=L; nS(n,2,1)=S; opL(n,2,1)={'Lz'}; opS(n,2,1)={'L+'}; ist_coeff{1}(n,2,1,1)=+1/2;       ist_coeff{2}(n,2,1,2)=-1/2;
                    nL(n,1,2)=L; nS(n,1,2)=S; opL(n,1,2)={'L+'}; opS(n,1,2)={'Lz'}; ist_coeff{1}(n,1,2,1)=-1/2;       ist_coeff{2}(n,1,2,2)=-1/2;
                    
                case 'z-'
                    
                    % Inform the user
                    report(spin_system,['(z,-) part of the anisotropic coupling for spins ' num2str(L) ',' num2str(S) '...']);
                    if norm(lam_coupling,2)>spin_system.tols.liouv_zero
                        report(spin_system,['  T[1,-1]:          0.5*(LzSm) x ' num2str(lam_coupling(3)/(2*pi),'%+0.5e') ' Hz']);
                    end
                    if norm(phi_coupling,2)>spin_system.tols.liouv_zero
                        report(spin_system,['  T[2,-1]:          0.5*(LzSm) x ' num2str(phi_coupling(4)/(2*pi),'%+0.5e') ' Hz']);
                    end
                    
                    % Prepare spherical tensor descriptors
                    nL(n,2,3)=L; nS(n,2,3)=S; opL(n,2,3)={'Lz'}; opS(n,2,3)={'L-'}; ist_coeff{1}(n,2,3,3)=+1/2;       ist_coeff{2}(n,2,3,4)=+1/2;
                    
                case '-z'
                    
                    % Inform the user
                    report(spin_system,['(-,z) part of the anisotropic coupling for spins ' num2str(L) ',' num2str(S) '...']);
                    if norm(lam_coupling,2)>spin_system.tols.liouv_zero
                        report(spin_system,['  T[1,-1]:         -0.5*(LmSz) x ' num2str(lam_coupling(3)/(2*pi),'%+0.5e') ' Hz']);
                    end
                    if norm(phi_coupling,2)>spin_system.tols.liouv_zero
                        report(spin_system,['  T[2,-1]:          0.5*(LmSz) x ' num2str(phi_coupling(4)/(2*pi),'%+0.5e') ' Hz']);
                    end
                    
                    % Prepare spherical tensor descriptors
                    nL(n,3,2)=L; nS(n,3,2)=S; opL(n,3,2)={'L-'}; opS(n,3,2)={'Lz'}; ist_coeff{1}(n,3,2,3)=-1/2;       ist_coeff{2}(n,3,2,4)=+1/2;
                    
                case 'T(L,-1)'
                    
                    % Inform the user
                    report(spin_system,['T(L,-1) part of the anisotropic coupling for spins ' num2str(L) ',' num2str(S) '...']);
                    if norm(lam_coupling,2)>spin_system.tols.liouv_zero
                        report(spin_system,['  T[1,-1]:    -0.5*(LmSz-LzSm) x ' num2str(lam_coupling(3)/(2*pi),'%+0.5e') ' Hz']);
                    end
                    if norm(phi_coupling,2)>spin_system.tols.liouv_zero
                        report(spin_system,['  T[2,-1]:     0.5*(LmSz+LzSm) x ' num2str(phi_coupling(4)/(2*pi),'%+0.5e') ' Hz']);
                    end
                    
                    % Prepare spherical tensor descriptors
                    nL(n,2,3)=L; nS(n,2,3)=S; opL(n,2,3)={'Lz'}; opS(n,2,3)={'L-'}; ist_coeff{1}(n,2,3,3)=+1/2;       ist_coeff{2}(n,2,3,4)=+1/2;
                    nL(n,3,2)=L; nS(n,3,2)=S; opL(n,3,2)={'L-'}; opS(n,3,2)={'Lz'}; ist_coeff{1}(n,3,2,3)=-1/2;       ist_coeff{2}(n,3,2,4)=+1/2;
                    
                case 'ignore'
                    
                    % Inform the user
                    report(spin_system,['anisotropic coupling ignored for spins ' num2str(L) ',' num2str(S) '.']);
                    
                otherwise
                    
                    % Bomb out with unexpected strength parameters
                    error(['unknown strength spec for the bilinear coupling between spins ' num2str(L) ' and ' num2str(S)]);
                    
            end
            
        end
        
    end
    
end
    
% Pack two-spin descriptor table
D2=table(reshape(nL, [9*size(pair_list,1) 1]),...
         reshape(nS, [9*size(pair_list,1) 1]),...
         reshape(opL,[9*size(pair_list,1) 1]),...
         reshape(opS,[9*size(pair_list,1) 1]),...
         reshape(isotropic,[9*size(pair_list,1) 1]),...
        [reshape(ist_coeff{1},[9*size(pair_list,1) 3])...
         reshape(ist_coeff{2},[9*size(pair_list,1) 5])],...
        [reshape(irr_comp{1}, [9*size(pair_list,1) 3])...
         reshape(irr_comp{2}, [9*size(pair_list,1) 5])],...
         'VariableNames',{'nL','nS','opL','opS','isotropic',...
                          'ist_coeff','irr_comp'});

% Kill insignificant rows
mask_a=(abs(D2.isotropic)       <spin_system.tols.liouv_zero);
mask_b=(sum(abs(D2.irr_comp),2) <spin_system.tols.liouv_zero);
mask_c=(sum(abs(D2.ist_coeff),2)<spin_system.tols.liouv_zero);
D2(mask_a&(mask_b|mask_c),:)=[];

% Merge descriptors 
descr=[D1; D2]; nterms=size(descr,1);
report(spin_system,[num2str(nterms) ' unique operators in the Hamiltonian descriptor.']);

% Tightest possible variable clean-up
clear('D1','D2','nL','nS','opL','opS','isotropic','ist_coeff',...
      'irr_comp','mask_a','mask_b','mask_c','L','S','coupling_iso',...
      'n','pair_list','quad_couplings');

% Use the cache record if one exists
if ismember('ham_cache',spin_system.sys.enable)

    % Combine descriptor, operator type, isotopes, basis, giant terms, and modes
    if isfield(spin_system.inter,'modes')
        ham_hash=md5_hash({descr,operator_type,spin_system.comp.iso_hash, ...
                           spin_system.bas.basis_hash,spin_system.inter.giant, ...
                           spin_system.inter.modes, ...
                           spin_system.inter.basefrqs});
    else
        ham_hash=md5_hash({descr,operator_type,spin_system.comp.iso_hash, ...
                           spin_system.bas.basis_hash,spin_system.inter.giant});
    end

    % Include rounding and storage policy in the cache identity
    ham_hash=md5_hash({ham_hash,spin_system.tols.liouv_zero,...
                      spin_system.tols.small_matrix,spin_system.tols.dense_matrix,...
                      ismember('clean-up',spin_system.sys.disable)});

    % Get ValueStore, unless the client has no parallel pool
    if ~isworkernode
        pool=gcp('nocreate');
        if isempty(pool)
            report(spin_system,'no parallel pool, Hamiltonian cache skipped.');
            store=[];
        else
            store=pool.ValueStore;
        end
    else
        store=getCurrentValueStore(); 
    end

    % Try to retrieve the operator from the ValueStore
    if (~isempty(store))&&build_aniso&&isKey(store,[ham_hash ':I'])...
                  &&isKey(store,[ham_hash ':Q'])

        % Load I and Q, report success, and return
        I=store([ham_hash ':I']); Q=store([ham_hash ':Q']);
        report(spin_system,'cache record used.'); return;

    elseif (~isempty(store))&&(~build_aniso)&&isKey(store,[ham_hash ':I'])

        % Load I, report success, and return
        I=store([ham_hash ':I']); 
        report(spin_system,'cache record used.'); return;

    else

        % Let the user know the Hamiltonian is being computed
        report(spin_system,'cache record not found, computing...');

    end

end

% Balance the descriptor
descr=descr(randperm(size(descr,1)),:);

% Set up operator array
oper=cell(size(descr,1),1);

% Strip the spin system object down to minimum size
parfor_ss.sys=spin_system.sys; parfor_ss.tols=spin_system.tols;
parfor_ss.bas=spin_system.bas; parfor_ss.comp=spin_system.comp;
parfor_ss.chem.parts=spin_system.chem.parts;

% Keep small exact Hilbert spaces on the caller using the existing size policy
nworkers=Inf;
if strcmp(spin_system.bas.formalism,'zeeman-hilb')&&...
   prod(spin_system.comp.mults)<=spin_system.tols.small_matrix
    nworkers=0;
end

% Parfor timing
if ~isworkernode&&(nworkers>0)

    % Collect operator assembly progress on the client
    D=parallel.pool.DataQueue;
    afterEach(D,@(~)parfor_progr);
    terms_done=0; last_toc=0;
    tic; do_diag=true;

else

    % Run without a progress queue
    do_diag=false; D=[]; tic;

end

% Parfor progress updater
function parfor_progr()
    terms_done=terms_done+1; last_message=toc-last_toc;
    if (last_message>5)||(terms_done==nterms)
        report(spin_system,[num2str(terms_done) '/' num2str(nterms) ' operators done, ' ...
                            num2str(terms_done/toc) ' operators per second.']); 
        last_toc=toc;
    end
end

% Extract sliced specifications without constructing a table for every operator
left_ops=descr.opL; right_ops=descr.opS;
left_spins=descr.nL; right_spins=descr.nS;

% Build component operators in XYZ form
report(spin_system,'building individual operators...');
parfor (n=1:nterms,nworkers)

    % Compute operator from specification
    if right_spins(n)==0
        oper{n}=operator(parfor_ss,left_ops(n),{left_spins(n)},operator_type,'xyz');
    else
        oper{n}=operator(parfor_ss,[left_ops(n),right_ops(n)],...
                                   {left_spins(n),right_spins(n)},operator_type,'xyz');
    end

    % Report progress
    if do_diag, send(D,n); end

end

% Inform the user
report(spin_system,['operator construction took ' num2str(toc()) ' seconds']);
report(spin_system,['operator array footprint: ' ...
                     num2str(whos('oper').bytes/1024^3) ' GB']);
clear('parfor_ss'); report(spin_system,'assembling the Hamiltonian...'); tic

% Get matrix dimension
dim=size(mprealloc(spin_system,0),1);

% Preallocate index arrays
max_nnz=0;
for n=1:nterms
    if abs(descr.isotropic(n))>spin_system.tols.liouv_zero
        max_nnz=max_nnz+size(oper{n},1);
    end
end
rows=zeros(max_nnz,1); cols=zeros(max_nnz,1);
vals=zeros(max_nnz,1); curr_idx=0;

% Assemble isotropic part in indexed form
for n=1:nterms

    % Skip negligible isotropic coefficients
    if abs(descr.isotropic(n))>spin_system.tols.liouv_zero

        % Retrieve the indexed operator and count its entries
        curr_oper=oper{n}; curr_oper_nnz=size(curr_oper,1);
        if curr_oper_nnz>0

            % Append the nonzero entries of the current operator
            idx_range=curr_idx+(1:curr_oper_nnz);
            rows(idx_range)=curr_oper(:,1);
            cols(idx_range)=curr_oper(:,2);
            vals(idx_range)=descr.isotropic(n)*curr_oper(:,3);
            curr_idx=curr_idx+curr_oper_nnz;

        end

    end

end

% Convert to sparse matrix
if curr_idx==0
    I=mprealloc(spin_system,0);
else
    I=sparse(rows(1:curr_idx),cols(1:curr_idx),vals(1:curr_idx),dim,dim); 
    I=clean_up(spin_system,I,spin_system.tols.liouv_zero);
end

% Assemble anisotropic part
if build_aniso

    % Rank loop
    for r=1:2

        % Preallocate output
        Q{r}=cell(2*r+1,2*r+1); %#ok<AGROW>

        % Projection loops
        for m=1:(2*r+1)

            % Process all components at this rank
            for k=1:(2*r+1)

                % Preallocate index arrays
                max_nnz=0;
                for n=1:nterms
                    coeff=descr.ist_coeff(n,r^2+k-1)*descr.irr_comp(n,r^2+m-1);
                    if abs(coeff)>spin_system.tols.liouv_zero
                        max_nnz=max_nnz+size(oper{n},1);
                    end
                end
                rows=zeros(max_nnz,1); cols=zeros(max_nnz,1);
                vals=zeros(max_nnz,1); curr_idx=0;

                % Assemble anisotropic part in indexed form
                for n=1:nterms

                    % Combine the interaction and operator coefficients
                    coeff=descr.ist_coeff(n,r^2+k-1)*descr.irr_comp(n,r^2+m-1);
                    if abs(coeff)>spin_system.tols.liouv_zero

                        % Retrieve the indexed operator and count its entries
                        curr_oper=oper{n}; curr_oper_nnz=size(curr_oper,1);
                        if curr_oper_nnz>0

                            % Append the nonzero entries of the current operator
                            idx_range=curr_idx+(1:curr_oper_nnz);
                            rows(idx_range)=curr_oper(:,1);
                            cols(idx_range)=curr_oper(:,2);
                            vals(idx_range)=coeff*curr_oper(:,3);
                            curr_idx=curr_idx+curr_oper_nnz;

                        end

                    end

                end

                % Convert to sparse matrix
                if curr_idx==0
                    Q{r}{k,m}=mprealloc(spin_system,0);
                else
                    J=sparse(rows(1:curr_idx),cols(1:curr_idx),vals(1:curr_idx),dim,dim);
                    Q{r}{k,m}=clean_up(spin_system,J,spin_system.tols.liouv_zero);
                end
                
            end

        end

    end

end

% Inform the user
report(spin_system,['Hamiltonian assembly took ' num2str(toc()) ' seconds']);

% Process giant spin Hamiltonian terms
if build_aniso

    % Detect the maximum spherical rank
    max_rank=max(cellfun(@numel,spin_system.inter.giant.coeff));
    report(spin_system,['maximum spherical rank in the giant spin Hamiltonian: ' num2str(max_rank)]);
    
    % Expand the data structure
    for r=1:max_rank
        if numel(Q)<r
            Q{r}=cell(2*r+1,2*r+1);
            Q{r}(1:(2*r+1),1:(2*r+1))={mprealloc(spin_system,0)};
        end
    end

    % Build the Hamiltonian
    for n=1:spin_system.comp.nspins
        
        % Loop over spherical ranks
        for r=1:numel(spin_system.inter.giant.coeff{n})
            
            % Select the retained giant-spin terms
            switch spin_system.inter.giant.strength{n}
                
                case 'strong'
                   
                    % Inform the user
                    report(spin_system,['complete giant spin Hamiltonian of rank ' num2str(r) ' for spin ' num2str(n) '...']);
                    
                    % Loop over spherical tensor indices
                    for k=1:(2*r+1)
                        
                        % Build the tensor spec
                        ist_spec=['T' num2str(r) ',' num2str(r-k+1)];
                        
                        % Inform the user
                        report(spin_system,['           ' ist_spec ' x ' ...
                               num2str(spin_system.inter.giant.coeff{n}{r}(k)/(2*pi),'%+0.5e') ' Hz']);
                        
                        % Get the irreducible spherical tensor
                        T=operator(spin_system,{ist_spec},{n},operator_type);
                        
                        % Loop over coefficient indices
                        for m=1:(2*r+1)
                            
                            % Operator building
                            Q{r}{k,m}=Q{r}{k,m}+T*spin_system.inter.giant.coeff{n}{r}(m);
                            
                        end
                        
                    end
                    
                case 'secular'
                    
                    % Inform the user
                    report(spin_system,['secular giant spin Hamiltonian of rank ' num2str(r) ' for spin ' num2str(n) '...']);
                    
                    % Build the tensor spec
                    ist_spec=['T' num2str(r) ',' num2str(0)];
                    
                    % Inform the user
                    report(spin_system,['           ' ist_spec ' x ' ...
                           num2str(spin_system.inter.giant.coeff{n}{r}(r+1)/(2*pi),'%+0.5e') ' Hz']);
                    
                    % Only use the zero projection for T_lm
                    T=operator(spin_system,{ist_spec},{n},operator_type);
                    
                    % Loop over coefficient indices
                    for m=1:(2*r+1)
                        
                        % Operator building
                        Q{r}{r+1,m}=Q{r}{r+1,m}+T*spin_system.inter.giant.coeff{n}{r}(m);
                        
                    end
                    
                case 'ignore'
                    
                    % Tell the user
                    report(spin_system,['giant spin Hamiltonian terms of rank ' num2str(r)...
                                        ' for spin ' num2str(n) ' have been ignored.']); 
                    
            end
            
        end
                    
    end
    
end

% Process bosonic mode terms
if isfield(spin_system.inter,'modes')

    % Catch missing mode assumption information
    if ~isfield(spin_system.inter.modes,'strength')
        error('mode assumption information is missing, run assume() before calling this function.');
    end

    % Shorthands for mode information and term strengths
    modes=spin_system.inter.modes; mstr=modes.strength;

    % Locate bosonic modes
    mode_list=find(ismember(spin_system.comp.types,{'C','V','T'}));

    % Decide mode energy reference frequencies
    mode_refs=zeros(1,spin_system.comp.nspins);
    if strcmp(mstr.frqs,'offset')

        % Build the particle connectivity graph from every coupling channel
        chan_flds={'exchange','dispersive','kerr','longitudinal',...
                   'coupling_mod','zeeman_mod'};
        conmat=speye(spin_system.comp.nspins);
        for n=1:numel(chan_flds)
            pairs=modes.(chan_flds{n});
            conmat=conmat|sparse(cell2mat(pairs(:,1)),cell2mat(pairs(:,2)),true,...
                                 spin_system.comp.nspins,spin_system.comp.nspins);
        end
        conmat=conmat|conmat';

        % Loop over connected subgraphs
        sci=scomponents(conmat);
        for n=unique(sci)'

            % Find member particles and member spins
            members=find(sci==n);
            spins_in=members(strcmp(spin_system.comp.types(members),'S'));

            % Move on if the subgraph has no modes
            if ~any(ismember(members,mode_list)), continue; end

            % Mode frame runs at the magnitude of the connected spin carrier
            if isempty(spins_in)
                omega_ref=0;
            else
                carrier_frqs=spin_system.inter.basefrqs(spins_in);
                if any(abs(carrier_frqs-carrier_frqs(1))>spin_system.tols.liouv_zero)
                    error('modes coupled to multiple spin species do not have a unique carrier.');
                end
                omega_ref=abs(carrier_frqs(1));
            end

            % Assign the reference to member modes without declared carriers
            sub_modes=reshape(intersect(members,mode_list),1,[]);
            no_carr=sub_modes(modes.carriers(sub_modes)==0);
            mode_refs(no_carr)=omega_ref;

            % Declared carriers must agree with the connected spin carrier
            for k=sub_modes
                if (modes.carriers(k)>0)&&(omega_ref>0)&&...
                   (abs(modes.carriers(k)-omega_ref)>spin_system.tols.liouv_zero*omega_ref)
                    error(['bosonic mode ' num2str(k) ' declares a carrier of ' ...
                           num2str(modes.carriers(k)/(2*pi)) ' Hz, but the spins it is '...
                           'connected to have a carrier of ' num2str(omega_ref/(2*pi)) ' Hz.']);
                end
            end

        end

        % Report modes that have been left at their laboratory frequency
        stray_modes=mode_list((mode_refs(mode_list)==0)&...
                              (modes.carriers(mode_list)==0)&...
                              (abs(modes.frqs(mode_list))>spin_system.tols.liouv_zero));
        for k=stray_modes
            report(spin_system,['WARNING - bosonic mode ' num2str(k) ' has no carrier reference, '...
                                'it stays at its laboratory frequency of ' ...
                                num2str(modes.frqs(k)/(2*pi)) ' Hz.']);
        end

    end

    % Process mode energy terms
    for k=mode_list

        % Apply the specified mode frequency approximation
        switch mstr.frqs

            case {'full','offset'}

                % Restore declared carriers only in the laboratory frame
                if strcmp(mstr.frqs,'full')
                    omega=modes.frqs(k)+modes.carriers(k);
                else
                    omega=modes.frqs(k)-mode_refs(k);
                end

                % Update the Hamiltonian
                if abs(omega)>spin_system.tols.liouv_zero

                    % Inform the user
                    report(spin_system,['energy term for bosonic mode ' num2str(k) '...']);
                    report(spin_system,['           (N) x ' num2str(omega/(2*pi)) ' Hz']);

                    % Add to the invariant part
                    I=I+omega*operator(spin_system,{'N'},{k},operator_type);

                elseif (mode_refs(k)~=0)||(modes.carriers(k)>0)

                    % Inform the user
                    report(spin_system,['bosonic mode ' num2str(k) ' is on resonance with its carrier.']);

                end

            case 'ignore'

                % Inform the user
                report(spin_system,['energy term ignored for bosonic mode ' num2str(k) '.']);

            otherwise

                % Bomb out with unexpected strength parameters
                error(['unknown strength specification for the energy of mode ' num2str(k)]);

        end

    end

    % Process mode anharmonicity terms
    for k=mode_list

        % Skip negligible anharmonicities
        if abs(modes.anharms(k))>spin_system.tols.liouv_zero

            % Select the retained anharmonicity terms
            switch mstr.anharms

                case 'full'

                    % Inform the user
                    report(spin_system,['anharmonicity term for bosonic mode ' num2str(k) '...']);
                    report(spin_system,['           (1/2)*(CCAA) x ' num2str(modes.anharms(k)/(2*pi)) ' Hz']);

                    % Add to the invariant part
                    I=I+(modes.anharms(k)/2)*operator(spin_system,{'CCAA'},{k},operator_type);

                case 'ignore'

                    % Inform the user
                    report(spin_system,['anharmonicity term ignored for bosonic mode ' num2str(k) '.']);

                otherwise

                    % Bomb out with unexpected strength parameters
                    error(['unknown strength specification for the anharmonicity of mode ' num2str(k)]);

            end

        end

    end

    % Process exchange coupling terms
    pairs=modes.exchange;
    for n=1:size(pairs,1)

        % Extract indices and the coupling constant
        [xr,xc,xj]=pairs{n,:};

        % Process the coupling
        switch mstr.exchange

            case {'strong','rwa','nonelec'}

                % Distinguish mode-mode and spin-mode pairs
                if ismember(xr,mode_list)&&ismember(xc,mode_list)

                    % Static exchange requires equal effective frame frequencies
                    if strcmp(mstr.frqs,'offset')&&(xj~=0)

                        % Undeclared carriers use the connected spin reference
                        frames=modes.carriers([xr xc])+mode_refs([xr xc]);
                        if abs(diff(frames))>spin_system.tols.liouv_zero*max(frames)
                            error(['exchange between modes ' int2str(xr) ' and ' int2str(xc)...
                                   ' requires a common carrier; specify detunings in that frame.']);
                        end

                    end

                    % Inform the user
                    report(spin_system,['flip-flop exchange coupling for modes ' num2str(xr) ',' num2str(xc) '...']);
                    report(spin_system,['           (CrAn+AnCr) x ' num2str(xj/(2*pi)) ' Hz']);

                    % Add the flip-flop terms between modes
                    I=I+xj*(operator(spin_system,{'C','A'},{xr,xc},operator_type)+...
                            operator(spin_system,{'A','C'},{xr,xc},operator_type));

                    % Add the counter-rotating terms unless the RWA applies
                    if ~strcmp(mstr.exchange,'rwa')

                        % Inform the user
                        report(spin_system,['           (CrCr+AnAn) x ' num2str(xj/(2*pi)) ' Hz']);

                        % Add the counter-rotating terms
                        I=I+xj*(operator(spin_system,{'C','C'},{xr,xc},operator_type)+...
                                operator(spin_system,{'A','A'},{xr,xc},operator_type));

                    end

                else

                    % Identify the spin and the mode
                    if ismember(xr,mode_list), ms=xr; ss=xc; else, ms=xc; ss=xr; end

                    % Electron-mode exchange is not secular in the rotating frame
                    if strcmp(mstr.exchange,'nonelec')&&...
                       strcmp(spin_system.comp.isotopes{ss}(1),'E')

                        % Inform the user and move on
                        report(spin_system,['exchange coupling ignored for particles ' ...
                                            num2str(xr) ',' num2str(xc) '.']);
                        continue;

                    end

                    % Co-rotating branch follows the sign of the spin carrier
                    if spin_system.inter.basefrqs(ss)<0
                        co_ops={'C','A'}; co_tag='(L+Cr+L-An)'; ctr_tag='(L+An+L-Cr)';
                    else
                        co_ops={'A','C'}; co_tag='(L+An+L-Cr)'; ctr_tag='(L+Cr+L-An)';
                    end

                    % Inform the user
                    report(spin_system,['Jaynes-Cummings exchange coupling for spin ' num2str(ss) ...
                                        ' and mode ' num2str(ms) '...']);
                    report(spin_system,['           ' co_tag ' x ' num2str(xj/(2*pi)) ' Hz']);

                    % Add the flip-flop terms between the spin and the mode
                    I=I+xj*(operator(spin_system,{'L+',co_ops{1}},{ss,ms},operator_type)+...
                            operator(spin_system,{'L-',co_ops{2}},{ss,ms},operator_type));

                    % Add the counter-rotating terms unless the RWA applies
                    if ~strcmp(mstr.exchange,'rwa')

                        % Inform the user
                        report(spin_system,['           ' ctr_tag ' x ' num2str(xj/(2*pi)) ' Hz']);

                        % Add the counter-rotating terms
                        I=I+xj*(operator(spin_system,{'L+',co_ops{2}},{ss,ms},operator_type)+...
                                operator(spin_system,{'L-',co_ops{1}},{ss,ms},operator_type));

                    end

                end

            case 'ignore'

                % Inform the user
                report(spin_system,['exchange coupling ignored for particles ' num2str(xr) ',' num2str(xc) '.']);

            otherwise

                % Bomb out with unexpected strength parameters
                error(['unknown strength specification for the exchange coupling of particles ' ...
                       num2str(xr) ',' num2str(xc)]);

        end

    end

    % Process cross-Kerr coupling terms
    pairs=modes.kerr;
    for n=1:size(pairs,1)

        % Extract indices and the coupling constant
        [xr,xc,xj]=pairs{n,:};

        % Process the coupling
        switch mstr.kerr

            case 'full'

                % Inform the user
                report(spin_system,['cross-Kerr coupling for modes ' num2str(xr) ',' num2str(xc) '...']);
                report(spin_system,['           (N)x(N) x ' num2str(xj/(2*pi)) ' Hz']);

                % Add to the invariant part
                I=I+xj*operator(spin_system,{'N','N'},{xr,xc},operator_type);

            case 'ignore'

                % Inform the user
                report(spin_system,['cross-Kerr coupling ignored for modes ' num2str(xr) ',' num2str(xc) '.']);

            otherwise

                % Bomb out with unexpected strength parameters
                error(['unknown strength specification for the cross-Kerr coupling of modes ' ...
                       num2str(xr) ',' num2str(xc)]);

        end

    end

    % Process longitudinal coupling terms
    pairs=modes.longitudinal;
    for n=1:size(pairs,1)

        % Extract indices and the coupling constant
        [xr,xc,xj]=pairs{n,:};

        % Process the coupling
        switch mstr.longitudinal

            case 'full'

                % Distinguish mode-mode and spin-mode pairs
                if ismember(xr,mode_list)&&ismember(xc,mode_list)

                    % Inform the user
                    report(spin_system,['radiation pressure coupling with the number '...
                                        'operator on mode ' num2str(xr) ' and the '...
                                        'quadrature on mode ' num2str(xc) '...']);
                    report(spin_system,['           N(Cr+An)/sqrt(2) x ' num2str(xj/(2*pi)) ' Hz']);

                    % Add to the invariant part
                    I=I+(xj/sqrt(2))*(operator(spin_system,{'N','C'},{xr,xc},operator_type)+...
                                      operator(spin_system,{'N','A'},{xr,xc},operator_type));

                else

                    % Identify the spin and the mode
                    if ismember(xr,mode_list), ms=xr; ss=xc; else, ms=xc; ss=xr; end

                    % Inform the user
                    report(spin_system,['longitudinal coupling for spin ' num2str(ss) ...
                                        ' and mode ' num2str(ms) '...']);
                    report(spin_system,['           Lz(Cr+An)/sqrt(2) x ' num2str(xj/(2*pi)) ' Hz']);

                    % Add to the invariant part
                    I=I+(xj/sqrt(2))*(operator(spin_system,{'Lz','C'},{ss,ms},operator_type)+...
                                      operator(spin_system,{'Lz','A'},{ss,ms},operator_type));

                end

            case 'ignore'

                % Inform the user
                report(spin_system,['longitudinal coupling ignored for particles ' ...
                                    num2str(xr) ',' num2str(xc) '.']);

            otherwise

                % Bomb out with unexpected strength parameters
                error(['unknown strength specification for the longitudinal coupling of particles ' ...
                       num2str(xr) ',' num2str(xc)]);

        end

    end

    % Process dispersive coupling terms
    pairs=modes.dispersive;
    for n=1:size(pairs,1)

        % Extract indices and the coupling constant
        [xr,xc,xj]=pairs{n,:};

        % Identify the spin and the mode
        if ismember(xr,mode_list), ms=xr; ss=xc; else, ms=xc; ss=xr; end

        % Process the coupling
        switch mstr.dispersive

            case 'full'

                % Inform the user
                report(spin_system,['dispersive coupling for spin ' num2str(ss) ...
                                    ' and mode ' num2str(ms) '...']);
                report(spin_system,['           Lz(N) x ' num2str(xj/(2*pi)) ' Hz']);

                % Add to the invariant part
                I=I+xj*operator(spin_system,{'Lz','N'},{ss,ms},operator_type);

            case 'ignore'

                % Inform the user
                report(spin_system,['dispersive coupling ignored for particles ' ...
                                    num2str(xr) ',' num2str(xc) '.']);

            otherwise

                % Bomb out with unexpected strength parameters
                error(['unknown strength specification for the dispersive coupling of particles ' ...
                       num2str(xr) ',' num2str(xc)]);

        end

    end

    % Process spin Hamiltonian modulation terms
    mod_names={'coupling_mod','zeeman_mod'};
    for f=1:2

        % Find declared modulation entries
        pairs=modes.(mod_names{f});

        % Move on if no entries are declared
        if isempty(pairs), continue; end

        % Decide the retention
        switch mstr.(mod_names{f})

            case 'ignore'

                % Inform the user
                report(spin_system,[mod_names{f} ' terms ignored.']);

            case 'full'

                % Loop over mode pairs
                for n=1:size(pairs,1)

                    % Extract mode indices and derivative orders
                    [k1,k2,dorders]=pairs{n,:};

                    % Loop over derivative orders
                    for ord=1:numel(dorders)

                        % Move on if this order is not declared
                        if isempty(dorders{ord}), continue; end

                        % Get the mode quadrature factor expansion
                        [mops,midx,mcoeff]=mode_quads(ord,k1,k2);

                        % Find declared spin blocks
                        if f==1
                            blocks=dorders{ord};
                        else
                            spins=find(~cellfun(@isempty,dorders{ord}));
                            indices=num2cell(spins(:));
                            blocks=[indices indices reshape(dorders{ord}(spins),[],1)];
                        end

                        % Loop over spin blocks
                        for m=1:size(blocks,1)

                            % Extract the spin indices and the derivative block
                            [ns,ps,dblock]=blocks{m,:};

                            % Move on if the block is insignificant
                            if norm(dblock(:),2)<spin_system.tols.liouv_zero, continue; end

                            % Catch spin-1/2 quadratic forms
                            if (f==1)&&(ns==ps)&&(spin_system.comp.mults(ns)==2)
                                report(spin_system,['same-spin modulation term is zero for spin-1/2 particle ' ...
                                                    num2str(ns) ', skipped.']);
                                continue;
                            end

                            % Inform the user
                            report(spin_system,[mod_names{f} ' term, order ' num2str(ord) ...
                                                ', modes ' num2str(k1) ',' num2str(k2) ...
                                                ', spin block ' num2str(ns) ',' num2str(ps) ...
                                                ', norm ' num2str(norm(dblock(:),2)/(2*pi)) ' Hz']);

                            % Get the spin operator factor expansion
                            [sops,sidx,scoeff]=spin_facts(dblock,ns,ps);

                            % Assemble the operator products
                            for p=1:numel(sops)
                                for q=1:numel(mops)
                                    coeff=scoeff(p)*mcoeff(q);
                                    if abs(coeff)>spin_system.tols.liouv_zero
                                        I=I+coeff*operator(spin_system,[sops{p} mops{q}],...
                                                           [sidx{p} midx{q}],operator_type);
                                    end
                                end
                            end

                        end

                    end

                end

            otherwise

                % Bomb out with unexpected strength parameters
                error(['unknown strength specification for ' mod_names{f} ' terms.']);

        end

    end

end

% Remind the user about the anisotropic part
if ~build_aniso
    report(spin_system,'WARNING - only the isotropic part has been returned.');
end

% Warn about all-zero Hamiltonians
if (~build_aniso)&&(nnz(I)==0)
    report(spin_system,'WARNING - the Hamiltonian is ALL ZERO.');
end

% Print memory diagnostics
I_whos=whos('I'); report(spin_system,['memory footprint of I array: ' num2str(I_whos.bytes/1024^3) ' GB']);
if build_aniso
    Q_whos=whos('Q'); report(spin_system,['memory footprint of Q array: ' num2str(Q_whos.bytes/1024^3)  ' GB']);
end

% Update the cache if caching is beneficial
if ismember('ham_cache',spin_system.sys.enable)

    % Update the cache: isotropic part
    if (~isempty(store))&&(~isKey(store,[ham_hash ':I']))
        put(store,{[ham_hash ':I']},{I});
    end

    % Update the cache: anisotropic part
    if (~isempty(store))&&build_aniso&&(~isKey(store,[ham_hash ':Q']))
        put(store,{[ham_hash ':Q']},{Q});
    end

end

end

% Mode quadrature factor expansion into ladder operator products
function [mops,midx,mcoeff]=mode_quads(order,k1,k2)
if order==1

    % First derivative quadrature is sqrt(1/2)*(Cr+An)
    mops={{'C'},{'A'}}; midx={{k1},{k1}};
    mcoeff=[sqrt(1/2) sqrt(1/2)];

elseif k1==k2

    % Same-mode Raman quadrature is (1/4)*(Cr+An)^2
    mops={{'CC'},{'CA'},{'AC'},{'AA'}};
    midx={{k1},{k1},{k1},{k1}};
    mcoeff=[1/4 1/4 1/4 1/4];

else

    % Mixed-mode Raman quadrature is (1/2)*(Cr+An)x(Cr+An)
    mops={{'C','C'},{'C','A'},{'A','C'},{'A','A'}};
    midx={{k1,k2},{k1,k2},{k1,k2},{k1,k2}};
    mcoeff=[1/2 1/2 1/2 1/2];

end
end

% Spin operator factor expansion for Hamiltonian modulation blocks
function [sops,sidx,scoeff]=spin_facts(dblock,ns,ps)
if isequal(size(dblock),[1 3])

    % Effective field vectors expand into single-spin operators
    sops={{'L+'},{'L-'},{'Lz'}}; sidx={{ns},{ns},{ns}};
    scoeff=[(dblock(1)-1i*dblock(2))/2 (dblock(1)+1i*dblock(2))/2 dblock(3)];

elseif ns==ps

    % Same-spin quadratic forms expand into second-rank tensors
    [iso,lam,phi]=mat2sphten(dblock);
    if (abs(iso)>1e-6*norm(phi,2))||(norm(lam,2)>1e-6*norm(phi,2))
        error('same-spin modulation tensors must be traceless and symmetric.');
    end
    sops={{'T2,+2'},{'T2,+1'},{'T2,0'},{'T2,-1'},{'T2,-2'}};
    sidx={{ns},{ns},{ns},{ns},{ns}}; scoeff=phi;

else

    % Bilinear forms expand into raising, lowering, and z operator pairs
    wmat=[1/2 1/2 0; -1i/2 1i/2 0; 0 0 1];
    bmat=wmat.'*dblock*wmat; base={'L+','L-','Lz'};
    sops=cell(1,9); sidx=cell(1,9); scoeff=zeros(1,9);
    for p=1:3
        for q=1:3
            sops{3*(p-1)+q}={base{p},base{q}};
            sidx{3*(p-1)+q}={ns,ps};
            scoeff(3*(p-1)+q)=bmat(p,q);
        end
    end

end
end

% Consistency enforcement
function grumble(spin_system,operator_type)
if ~isfield(spin_system,'bas')
    error('basis set information is missing, run basis() before calling this function.');
end
if (~isfield(spin_system.inter.coupling,'strength'))||...
   (~isfield(spin_system.inter.zeeman,'strength'))     
    error('assumption information is missing, run assume() before calling this function.');
end
if (~ischar(operator_type))||...
   (~ismember(operator_type,{'left','right','comm','acomm'}))
    error('incorrect operator type specification.');
end
end

% IK's 2018 email to the European Research Council:
%
% Dear ERC,
% 
% I appreciate the panel invitation, but I must decline - making over a hundred
% skilled, persistent, brilliant and motivated enemies in the space of one week
% is not something I would be willing to do for any amount of money!  
% 
% It is also ironic that I should receive this invitation from an organisation
% that keeps rejecting my own proposals. This looks to me like being repeatedly 
% rejected for a date, and then asked by the same girl to share my views on the
% other guys she considers dating.
% 
% I am afraid not, and I would make the same suggestion as the one I had always
% been making in such cases since I was twelve: go ask somebody who you are ac-
% tually funding.
% 
% Yours sincerely,
% Ilya Kuprov.


% Computes resonance fields. For a Hamiltonian Hc+B*Hz, returns all 
% magnetic fields B for which the difference between two eigenvalues
% of Hc+B*Hz is equal to the frequency provided, and the transition
% moment across the specified operator Hmw is significant. Syntax:
%
%  tran=eigenfields(spin_system,parameters,Hz,Hc,Hmw)
%
% Parameters:
%
%     Hz  -  pre-oriented field-dependent laboratory frame
%            Hamiltonian operator (Hilbert space) or commutation supe-
%            roperator (Liouville space), normalised to 1 Tesla
%
%     Hc  -  pre-oriented field-independent laboratory frame
%            Hamiltonian operator (Hilbert space) or commutation supe-
%            roperator (Liouville space), containing couplings and
%            offsets
%
%     Hmw -  observable operator (Hilbert space) or observable
%            vector (Liouville space), without the amplitude 
%            prefactor
%
%     parameters.window   -  magnet field window, Tesla
%
%     parameters.mw_freq  -  microwave frequency, Hz
%
%     parameters.orientation - [alpha beta gamma] in radians, required
%                              only by the rho0 callback; these angles
%                              do not rotate the input matrices
%
%     parameters.rho0     -  optional Hilbert-space density matrix or
%                            function f(B,alpha,beta,gamma) returning
%                            one, with B in Tesla. The default is
%                            thermal equilibrium for Hc+B*Hz.
%
%     parameters.tm_tol   -  absolute cutoff on the squared
%                            microwave matrix element
%
%     parameters.pp_tol   -  peak position tolerance in Tesla,
%                            this should be much smaller than
%                            the typical line width
%
%     parameters.fwhm     -  transition full width at half
%                            maximum, Tesla
%
%     parameters.rspt_order - perturbation theory order to use
%                             to account for the off-diagonal
%                             part of the Hamiltonian, Inf for
%                             exact diagonalisation
%
% Outputs:
%
%     tran.tf     -  vector of transition fields in Tesla
%
%     tran.tm     -  squared microwave matrix elements, without
%                    population factors
%
%     tran.tw     -  vector of transition FWHMs in Tesla
%
%     tran.pd     -  population differences in Hilbert space; a vector
%                    of ones in Liouville space, not populations
%
%     tran.ti     -  transition identity array, one row per transition
%
%     tran.tj     -  vector of scaled field-sweep Jacobians
%
% ilya.kuprov@weizmann.ac.il
%
% <https://spindynamics.org/wiki/index.php?title=eigenfields.m>

function tran=eigenfields(spin_system,parameters,Hz,Hc,Hmw)

% Check consistency
grumble(spin_system,parameters,Hz,Hc);

% The supplied Zeeman pencil is normalised to one Tesla
spin_system.inter.magnet=1;

% Get frequency gap tolerance in rad/s
frq_gap_tol=abs(spin('E')*parameters.pp_tol);

% Cubic spline root tolerance
root_tol=sqrt(eps);

% Get MW frequency in rad/s
omega=2*pi*parameters.mw_freq;

% Pathway selection
switch spin_system.bas.formalism
    
    case 'zeeman-hilb'
        
        % Hilbert space: initial field grid: trisect the window
        left_edge=min(parameters.window);
        right_edge=max(parameters.window);
        grid=[left_edge+0*(right_edge-left_edge)/3 ...
              left_edge+1*(right_edge-left_edge)/3 ...
              left_edge+2*(right_edge-left_edge)/3 ...
              left_edge+3*(right_edge-left_edge)/3];
          
        % Set up field grid data structures
        E= zeros([size(Hz,1) numel(grid)]); % Level energies
        LP=zeros([size(Hz,1) numel(grid)]); % Level populations
        dE=zeros([size(Hz,1) numel(grid)]); % dE/dB derivatives
        V=cell(1,numel(grid));              % Level eigenvectors
        T=cell(1,numel(grid));              % Transition moments

        % Populate field grid
        for n=1:numel(grid)

            % Sorted (ascending) energies, dE/dB derivatives, transition moments, level pops
            [E(:,n),V{n},dE(:,n),T{n},LP(:,n)]=rspt_eig(spin_system,parameters,Hz,Hc,Hmw,grid(n));
            
        end
        
        % Paint all intervals dirty
        converged=false(numel(grid)-1,1);
        
        % Iterative trisection
        while any(~converged)
            
            % Start at the leftmost point of the field grid
            new_grid=grid(1); new_E=E(:,1); new_dE=dE(:,1);
            new_T=T(1); new_V=V(1); new_LP=LP(:,1); new_conv=[];
            
            % Inspect old intervals
            for n=2:numel(grid)
                
                % Check for prior convergence
                if converged(n-1)
                    
                    % Inherit the flag
                    new_conv(end+1)=true();  %#ok<AGROW>
                    
                else
                    
                    % Field grid interval
                    dx=grid(n)-grid(n-1);
                    
                    % Predict midpoint energies in the eigensolver ordering
                    EmP1=herm_spline(E(:,n-1),dE(:,n-1)*dx,...
                                     E(:,n),  dE(:,n)*dx, ...
                                     (1/3)*ones(size(E,1),1));
                    EmP2=herm_spline(E(:,n-1),dE(:,n-1)*dx,...
                                     E(:,n),  dE(:,n)*dx, ...
                                     (2/3)*ones(size(E,1),1));
                    if ~isfield(spin_system.bas,'sym_fact')
                        EmP1=sort(EmP1); EmP2=sort(EmP2);
                    end
                                    
                    % Get eigensystem information for the grid midpoints
                    midp1=grid(n-1)+(1/3)*dx; midp2=grid(n-1)+(2/3)*dx;
                    [Em1,Vm1,dEm1,Tm1,LPm1]=rspt_eig(spin_system,parameters,Hz,Hc,Hmw,midp1);
                    [Em2,Vm2,dEm2,Tm2,LPm2]=rspt_eig(spin_system,parameters,Hz,Hc,Hmw,midp2);

                    % Append midpoints to the new field grid
                    new_grid((end+1):(end+2))=[midp1 midp2];
                    new_dE(:,(end+1):(end+2))=[dEm1 dEm2];
                    new_LP(:,(end+1):(end+2))=[LPm1 LPm2];
                    new_E(:,(end+1):(end+2))=[Em1 Em2];
                    new_T((end+1):(end+2))={Tm1 Tm2};
                    new_V((end+1):(end+2))={Vm1 Vm2};

                    % Check prediction accuracy
                    if (norm(EmP1-Em1,1)<frq_gap_tol)&&...
                       (norm(EmP2-Em2,1)<frq_gap_tol)
                        
                        % Paint new intervals clean
                        new_conv((end+1):(end+3))=true();
                        
                    else
                        
                        % Paint new intervals dirty
                        new_conv((end+1):(end+3))=false();     
                         
                    end
                    
                end
                
                % Inherit right point from old grid
                new_grid(end+1)=grid(n);   %#ok<AGROW>
                new_dE(:,end+1)=dE(:,n);   %#ok<AGROW>
                new_E(:,end+1)=E(:,n);     %#ok<AGROW>
                new_T{end+1}=T{n};         %#ok<AGROW>
                new_V{end+1}=V{n};         %#ok<AGROW>
                new_LP(:,end+1)=LP(:,n);   %#ok<AGROW>
                
            end
            
            % New field grid becomes old
            E=new_E; dE=new_dE; grid=new_grid;
            T=new_T; V=new_V; LP=new_LP; converged=new_conv;

            % Complain and bomb out if the field grid becomes too large
            if numel(grid)>1e3, error('field grid construction failed'); end
            
        end
        
        % Reorder eigenstates by maximum overlap between field knots
        for n=2:numel(grid)

            % Build a one-to-one state assignment
            perm=track_states(V{n-1},V{n});

            % Reorder right-knot quantities into left-knot labelling
            E(:,n)=E(perm,n); dE(:,n)=dE(perm,n);
            LP(:,n)=LP(perm,n); V{n}=V{n}(:,perm);
            T{n}=T{n}(perm,perm);

        end

        % Mark active level pairs
        pair_active=false(size(E,1));
        for n=1:numel(T)
            pair_active=pair_active|(T{n}>parameters.tm_tol);
        end

        % Compile the active level pair list
        [source,destin]=find(pair_active);

        % Get the outputs started
        tran.tf=[]; tran.tm=[]; tran.tw=[]; 
        tran.pd=[]; tran.tj=[]; tran.ti=zeros(0,3);

        % Initialise branch counters
        pair_branch=zeros(size(E,1));

        % Loop over grid intervals
        for n=2:numel(grid)
            
            % Grid interval
            dx=grid(n)-grid(n-1);

            % State overlap between field knots
            if isempty(source), continue; end
            state_ovlp=abs(V{n-1}'*V{n}).^2;
            
            % Loop over source-destination pairs
            for k=1:numel(source)
                
                % Get spline coefficients (x^3 -> x^0) for energies in this interval
                source_spline=[dE(source(k),n-1)*dx E(source(k),n-1) ...
                               dE(source(k),n)*dx   E(source(k),n)]*[ 1 -2  1  0;
                                                                      2 -3  0  1;
                                                                      1 -1  0  0;
                                                                     -2  3  0  0];
                destin_spline=[dE(destin(k),n-1)*dx E(destin(k),n-1) ...
                               dE(destin(k),n)*dx   E(destin(k),n)]*[ 1 -2  1  0;
                                                                      2 -3  0  1;
                                                                      1 -1  0  0;
                                                                     -2  3  0  0];

                % Energies must be omega apart
                destin_spline(4)=destin_spline(4)-omega;

                % Get the cubic equation coefficients
                gap_spline=destin_spline-source_spline;

                % Find all real roots inside the field interval
                root_list=cubic_roots(gap_spline,root_tol);

                % Identify extrema requiring a direct resonance check
                turn_list=cubic_roots([0 3*gap_spline(1) ...
                                         2*gap_spline(2) ...
                                           gap_spline(3)],root_tol);
                turn_gap=gap_spline(1)*turn_list.^3+...
                         gap_spline(2)*turn_list.^2+...
                         gap_spline(3)*turn_list+...
                         gap_spline(4);
                refine=any(abs(turn_gap)<frq_gap_tol);
                if refine

                    % Evaluate the tracked gap and its field derivative
                    pair=[source(k) destin(k)];
                    gap=@(x,order)tracked_gap(spin_system,parameters,Hz,Hc,Hmw,...
                                              grid(n-1)+x*dx,V{n-1},pair,omega,order);

                    % Separate the two possible derivative roots
                    edges=[0 (turn_list(1:end-1)+turn_list(2:end))/2 1];
                    cuts=[0 1];
                    for m=1:numel(turn_list)

                        % Locate the actual extremum within its bracket
                        bracket=edges(m:m+1);
                        if isinf(parameters.rspt_order)

                            % Exact eigenvectors give Hellmann-Feynman derivatives
                            if gap(bracket(1),1)*gap(bracket(2),1)<0
                                cuts(end+1)=fzero(@(x)gap(x,1),bracket); %#ok<AGROW>
                            end

                        else

                            % Approximate eigenvectors need not differentiate truncated energies
                            sense=sign(3*gap_spline(1)*turn_list(m)+gap_spline(2));
                            objective=@(x)sense*gap(x,0);
                            [turn,value]=fminbnd(objective,bracket(1),bracket(2),...
                                                optimset('TolX',eps));

                            % Exclude boundary minima on monotone segments
                            if value<min(arrayfun(objective,bracket))
                                cuts(end+1)=turn; %#ok<AGROW>
                            end

                        end

                    end

                    % Accept contact only within the energy roundoff scale
                    cuts=sort(cuts);
                    residual=arrayfun(@(x)gap(x,0),cuts);
                    energy_scale=max(abs(E(:,n-1:n)),[],'all');
                    residual(abs(residual)<=2*size(E,1)*eps(energy_scale))=0;
                    root_list=cuts(residual==0);

                    % Bracket each crossing separately on the monotone pieces
                    for m=find(residual(1:end-1).*residual(2:end)<0)
                        root_list(end+1)=fzero(@(x)gap(x,0),cuts(m:m+1)); %#ok<AGROW>
                    end
                    root_list=sort(root_list);

                end
                if isempty(root_list), continue; end
                root_list=root_list([true abs(diff(root_list))>root_tol]);

                % Allow interpolation only at unrefined roots with stable state labels
                stable_states=(~refine)&&...
                              (state_ovlp(source(k),source(k))>0.5)&&...
                              (state_ovlp(destin(k),destin(k))>0.5);

                % Loop over all roots in this field interval
                for q=1:numel(root_list)

                    % Get the root coordinate
                    alpha=root_list(q);
                    if (alpha<=root_tol)&&(n>2), continue; end

                    % Interval edge transition moments
                    tm_left=T{n-1}(source(k),destin(k));
                    tm_right=T{n}(source(k),destin(k));

                    % Interval edge population differences
                    pd_left=LP(source(k),n-1)-LP(destin(k),n-1);
                    pd_right=LP(source(k),n)-LP(destin(k),n);

                    % Interpolate transition properties
                    tm_base=(1-alpha)*tm_left+alpha*tm_right;
                    pd_base=(1-alpha)*pd_left+alpha*pd_right;

                    % Get the transition frequency slope
                    jac_slope=(3*gap_spline(1)*alpha^2+2*gap_spline(2)*alpha+gap_spline(3))/dx;

                    % Thermal and callback populations can vary between field knots
                    if (~stable_states)||(~isfield(parameters,'rho0'))||isa(parameters.rho0,'function_handle')

                        % Evaluate the resonance properties at the interpolated field
                        reson_field=grid(n-1)+alpha*dx;
                        [~,V_root,dE_root,T_root,LP_root]=rspt_eig(spin_system,parameters,Hz,Hc,Hmw,reson_field);

                        % Match root eigenvectors to the left knot
                        perm=track_states(V{n-1},V_root);

                        % Reorder root quantities into left-knot labelling
                        dE_root=dE_root(perm);
                        T_root=T_root(perm,perm);
                        LP_root=LP_root(perm);
                        tm_base=T_root(source(k),destin(k));
                        pd_base=LP_root(source(k))-LP_root(destin(k));
                        jac_slope=dE_root(destin(k))-dE_root(source(k));

                    end

                    % Interior cuts are stationary even if approximate eigenvectors give a non-zero slope
                    if (jac_slope==0)||(refine&&any(alpha==cuts(2:end-1)))
                        tj_base=Inf;
                    else
                        tj_base=abs(spin('E'))/abs(jac_slope);
                    end

                    % Update the branch count for this level pair
                    pair_branch(source(k),destin(k))=pair_branch(source(k),destin(k))+1;

                    % Store interpolated transition moment
                    tran.tm(end+1)=tm_base; 

                    % Store population difference
                    tran.pd(end+1)=pd_base; 

                    % Store scaled field-sweep Jacobian
                    tran.tj(end+1)=tj_base; 

                    % Store the transition field
                    tran.tf(end+1)=grid(n-1)+alpha*dx;

                    % Get transition width (much to do here)
                    tran.tw(end+1)=parameters.fwhm; 

                    % Store transition identity
                    tran.ti(end+1,:)=[source(k) destin(k) pair_branch(source(k),destin(k))];

                end
                
            end
        
        end
        
    case {'zeeman-liouv','sphten-liouv'}
        
        % Liouville space formalism: set up the generalised eigenfield pencil
        left_mat=omega*eye(size(Hc))-full(Hc);
        right_mat=full(Hz);

        % Get all transitions
        [uv,tf]=eig(left_mat,right_mat,'vector');
        tran.tf=tf(:).';
        
        % Prune out unphysical results
        uv_norm=sqrt(sum(abs(uv).^2,1));
        resid=vecnorm(left_mat*uv-right_mat*(uv.*tf.'),2,1);
        resid_scale=norm(left_mat,2)+norm(right_mat,2)*max(1,abs(tf(:).'));
        complex_tf=abs(imag(tf(:).'))>1e-8*max(1,abs(real(tf(:).')));
        hit_list=(~isfinite(real(tf(:).')))|...
                 (~isfinite(imag(tf(:).')))|complex_tf|...
                 (~isfinite(uv_norm))|(uv_norm<sqrt(eps))|...
                 (resid>1e-8*resid_scale);
        tran.tf(hit_list)=[]; uv(:,hit_list)=[];
        tran.tf=real(tran.tf);
        
        % Prune out-of-window transitions
        hit_list=(tran.tf<min(parameters.window))|...
                 (tran.tf>max(parameters.window));
        uv(:,hit_list)=[]; tran.tf(hit_list)=[];

        % Normalise dyadics
        uv_norm=sqrt(sum(abs(uv).^2,1)); uv=uv./uv_norm;
        
        % Match the bare microwave operator to unit Frobenius dyadics
        if strcmp(spin_system.bas.formalism,'sphten-liouv')
            for s=1:spin_system.bas.nsubst
                rows=spin_system.bas.offsets(s)+(1:spin_system.bas.nstates(s));
                dim=prod(spin_system.comp.mults(spin_system.chem.parts{s}));
                Hmw(rows)=sqrt(dim)*Hmw(rows);
            end
        end
        tran.tm=abs(Hmw'*uv).^2;

        % Compute scaled field-sweep Jacobians
        jac_slope=real(sum(conj(uv).*(right_mat*uv),1));
        tran.tj=abs(spin('E'))./abs(jac_slope);

        % Unit pop diffs for now
        tran.pd=ones(size(tran.tm));

        % Get transition widths (much to do here)
        tran.tw=ones(size(tran.tm))*parameters.fwhm;

        % Use the generalised eigenvector ordinal as transition identity
        tran.ti=(1:numel(tran.tf)).';

    otherwise
        
        % Complain and bomb out
        error('unexpected formalism specification');
    
end

% Prune insignificant transition moments
hit_list=(tran.tm<parameters.tm_tol);
tran.tf(hit_list)=[]; tran.tm(hit_list)=[];
tran.tw(hit_list)=[]; tran.pd(hit_list)=[]; 
tran.tj(hit_list)=[]; tran.ti(hit_list,:)=[];

% Reshape into columns and sort
[tran.tf,idx]=sort(tran.tf(:)); 
tran.tm=tran.tm(:); tran.tm=tran.tm(idx);
tran.tw=tran.tw(:); tran.tw=tran.tw(idx);
tran.pd=tran.pd(:); tran.pd=tran.pd(idx);
tran.tj=tran.tj(:); tran.tj=tran.tj(idx);
tran.ti=tran.ti(idx,:);

% Blank coordinates for later
tran.xyz=[NaN; NaN; NaN];

end

% Evaluate a tracked transition residual or its field derivative
function value=tracked_gap(spin_system,parameters,Hz,Hc,Hmw,field,left,pair,omega,order)

% Match the eigensystem to the left knot
[energies,vectors,slopes]=rspt_eig(spin_system,parameters,Hz,Hc,Hmw,field);
perm=track_states(left,vectors);
idx=perm(pair);

% Return the requested quantity
if order==0
    value=energies(idx(2))-energies(idx(1))-omega;
else
    value=slopes(idx(2))-slopes(idx(1));
end

end

% Match eigenvectors by descending overlap without reusing a state
function perm=track_states(left,right)

% Build a one-to-one state assignment
state_ovlp=abs(left'*right);
perm=zeros(size(left,2),1);
state_hit=false(size(left,2),1);
for k=1:size(left,2)

    % Match the largest remaining eigenvector overlap
    [max_ovlp,linear_idx]=max(state_ovlp(:));
    if max_ovlp<sqrt(eps), error('state tracking failed'); end
    [left_idx,right_idx]=ind2sub(size(state_ovlp),linear_idx);
    perm(left_idx)=right_idx;
    state_hit(left_idx)=true;
    state_ovlp(left_idx,:)=-Inf;
    state_ovlp(:,right_idx)=-Inf;

end
if any(~state_hit), error('state tracking failed'); end

end

% Consistency enforcement
function grumble(spin_system,parameters,Hz,Hc)
if (~isnumeric(Hc))||(size(Hc,1)~=size(Hc,2))||...
   (~isnumeric(Hz))||(size(Hz,1)~=size(Hz,2))||...
   (size(Hc,1)~=size(Hz,1))
    error('Hc and Hz must be square matrices of the same size.');
end
if (~ishermitian(Hc))||(~ishermitian(Hz))
    error('Hc and Hz must be Hermitian.');
end
if ~isfield(parameters,'mw_freq')
    error('resonance frequency must be supplied in parameters.mw_freq field.');
end
if ~isfield(parameters,'window')
    error('field window must be supplied in parameters.window field.');
end
if ~isfield(parameters,'pp_tol')
    error('peak position tolerance must be supplied in parameters.pp_tol field.');
end
if ~isfield(parameters,'tm_tol')
    error('transition moment tolerance must be supplied in parameters.tm_tol field.');
end
if ~isfield(parameters,'fwhm')
    error('transition FWHM must be supplied in parameters.fwhm field.');
end
if (~isnumeric(parameters.mw_freq))||...
   (~isreal(parameters.mw_freq))||...
   (~isscalar(parameters.mw_freq))
    error('parameters.mw_freq must be a real scalar.');
end
if (~isnumeric(parameters.pp_tol))||...
   (~isreal(parameters.pp_tol))||...
   (~isscalar(parameters.pp_tol))
    error('parameters.pp_tol must be a real scalar.');
end
if (~isnumeric(parameters.tm_tol))||...
   (~isreal(parameters.tm_tol))||...
   (~isscalar(parameters.tm_tol))
    error('parameters.tm_tol must be a real scalar.');
end
if (~isnumeric(parameters.fwhm))||...
   (~isreal(parameters.fwhm))||...
   (~isscalar(parameters.fwhm))||...
   (parameters.fwhm<=0)
    error('parameters.fwhm must be a positive real scalar.');
end
if (~isnumeric(parameters.window))||...
   (~isreal(parameters.window))||...
   (numel(parameters.window)~=2)
    error('parameters.window must have two real elements.');
end
if strcmp(spin_system.bas.formalism,'zeeman-hilb')
    if ~isfield(parameters,'rspt_order')
        error('perturbation theory order must be supplied in parameters.rspt_order field.');
    end
    if (~isnumeric(parameters.rspt_order))||(~isreal(parameters.rspt_order))||...
       (~isscalar(parameters.rspt_order))||((mod(parameters.rspt_order,1)~=0)&&...
       (~isinf(parameters.rspt_order)))||(parameters.rspt_order<0)
        error('parameters.rspt_order must be a non-negative integer or Inf.');
    end
end
end

% But even in my life I saw the leaching of spirit. A surfeit of 
% honey cloys the tongue; a surfeit of wine addles the brain; so
% a surfeit of ease guts a man of strength. Light, warmth, food,
% water were free to all men, and gained by a minimum of effort.
% So the people of Ampridatvir, released from toil, gave increa-
% sing attention to faddishness, perversity, and the occult.
%
% Jack Vance, "The Dying Earth"


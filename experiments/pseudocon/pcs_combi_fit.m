% Combinatorial PCS fitting function. Takes into account potential am-
% biguities in diamagnetic and paramagnetic NMR assignments. Syntax:
%
%     [d_shifts,p_shifts,pcs_theo,...
%               pcs_expt,chi,total_theo]=pcs_combi_fit(parameters)
%
% Parameters:
%
%     parameters.hfcs   - cell array of 3x3 hyperfine tensors,
%                         in Gauss, usually out of gparse() or
%                         something similar
%
%     parameters.isotopes - cell array of isotope labels, e.g.
%                           {'1H','1H'}, one per spin in group
%                           order, then in order within each group
%
%     parameters.spin_groups - cell array of nonempty index vectors into
%                              hfcs, e.g. {[28 22 30]; [25 33 81]}
%
%     parameters.d_shifts - vector of diamagnetic shifts in ppm,
%                           one entry per spin group
%
%     parameters.p_shifts - vector of paramagnetic shifts in ppm,
%                           one entry per spin group
%
% Different groups may have equal shifts. Only the tensors and
% shifts are expanded over the groups; isotope labels are used
% in the order supplied.
%
%     parameters.d_ambig - a cell array of integer vectors spe-
%                          cifying the groups for which the dia-
%                          magnetic assignment can potentially
%                          be swapped around.
%
%     parameters.p_ambig - a cell array of integer vectors spe-
%                          cifying the groups for which the para-
%                          magnetic assignment can potentially
%                          be swapped around.
%
% Each ambiguity list must be a nonempty cell vector of nonempty
% row vectors of spin group indices. An index may occur only once
% per list. Omitted groups stay fixed; use {1} for no swaps.
%
% Outputs:
%
%     d_shifts - diamagnetic chemical shifts, optimally permuted
%
%     p_shifts - paramagnetic chemical shifts, optimally permuted
%
%     pcs_theo - theoretical pseudocontact shifts
%
%     pcs_expt - experimental pseudocontact shifts from optimally
%                permuted assignments
%
%     chi      - rank 2 part of the magnetic susceptibility tensor,
%                in cubic Angstrom
%
%     total_theo - theoretical total NMR chemcial shifts, computed
%                  as a sum of d_shifts and pcs_theo
%
% ilya.kuprov@weizmann.ac.il
% e.suturina@bath.ac.uk
%
% <https://spindynamics.org/wiki/index.php?title=pcs_combi_fit.m>

function [d_shifts,p_shifts,pcs_theo,pcs_expt,chi,total_theo]=pcs_combi_fit(parameters)

% Check consistency
grumble(parameters);

% Use a common index class for concatenation and Kronecker products
parameters.d_ambig=cellfun(@double,parameters.d_ambig,'UniformOutput',false);
parameters.p_ambig=cellfun(@double,parameters.p_ambig,'UniformOutput',false);

% Build diamagnetic shift permutation table
perm_table_d=perms(parameters.d_ambig{1});
for n=2:numel(parameters.d_ambig)
    local_perms=perms(parameters.d_ambig{n});
    perm_table_d=[kron(perm_table_d,ones(size(local_perms,1),1)) kron(ones(size(perm_table_d,1),1),local_perms)];
end
disp([num2str(size(perm_table_d,1)) ' diamagnetic shift permutations']);
diamag_shift_perms=zeros(size(perm_table_d,1),numel(parameters.d_shifts));

% The final row of the permutation product lists the original block indices
for n=1:size(perm_table_d,1)
    diamag_shift_perms(n,:)=parameters.d_shifts;
    diamag_shift_perms(n,perm_table_d(end,:))=diamag_shift_perms(n,perm_table_d(n,:));
end

% Build paramagnetic shift permutation table
perm_table_p=perms(parameters.p_ambig{1});
for n=2:numel(parameters.p_ambig)
    local_perms=perms(parameters.p_ambig{n});
    perm_table_p=[kron(perm_table_p,ones(size(local_perms,1),1)) kron(ones(size(perm_table_p,1),1),local_perms)];
end
disp([num2str(size(perm_table_p,1)) ' paramagnetic shift permutations']);
paramag_shift_perms=zeros(size(perm_table_p,1),numel(parameters.p_shifts));

% The final row of the permutation product lists the original block indices
for n=1:size(perm_table_p,1)
    paramag_shift_perms(n,:)=parameters.p_shifts;
    paramag_shift_perms(n,perm_table_p(end,:))=paramag_shift_perms(n,perm_table_p(n,:));
end

% Compute permutation scores
N=size(diamag_shift_perms,1); M=size(paramag_shift_perms,1); score=zeros(N*M,1);
disp(['Evaluating a total of ' num2str(N*M) ' permutations...']);
parfor n=1:N*M %#ok<*PFBNS>
    
    % Disentangle indices
    [d_index,p_index]=ind2sub([N M],n);
    
    % Compute pseudocontact shifts
    pcs=paramag_shift_perms(p_index,:)-diamag_shift_perms(d_index,:); 
    
    % Build the input arrays
    hfcs=cell(sum(cellfun(@numel,parameters.spin_groups(:))),1); p=1;
    pcs_expt=zeros(sum(cellfun(@numel,parameters.spin_groups(:))),1); 
    for k=1:numel(parameters.spin_groups)
        for m=1:numel(parameters.spin_groups{k})
            hfcs{p}=parameters.hfcs{parameters.spin_groups{k}(m)};
            pcs_expt(p)=pcs(k); p=p+1;
        end
    end
    
    % Get the assignment score
    [~,score(n)]=pcs2chi(hfcs,pcs_expt,parameters.isotopes);
    
end

% Find the shift permutations that led to the best score
[min_score,n]=min(score);
[d_index,p_index]=ind2sub([N M],n);
d_shifts=diamag_shift_perms(d_index,:);
p_shifts=paramag_shift_perms(p_index,:);
disp(['Minimum score: ' num2str(min_score)]);

% Build the input arrays
hfcs=cell(sum(cellfun(@numel,parameters.spin_groups(:))),1); p=1;
pcs_expt=zeros(sum(cellfun(@numel,parameters.spin_groups(:))),1);
for k=1:numel(parameters.spin_groups)
    for m=1:numel(parameters.spin_groups{k})
        hfcs{p}=parameters.hfcs{parameters.spin_groups{k}(m)};
        pcs_expt(p)=p_shifts(k)-d_shifts(k); p=p+1;
    end
end

% Recover the susceptibility
chi=pcs2chi(hfcs,pcs_expt,parameters.isotopes);

% Compute the predicted pseudocontact shifts
pcs_theo=zeros(numel(hfcs),1);
for k=1:numel(hfcs)
    pcs_theo(k)=hfc2pcs(hfcs{k},chi,parameters.isotopes{k});
end

% Compute the predicted total shifts
total_theo=pcs_theo+repelem(d_shifts(:),cellfun(@numel,parameters.spin_groups(:)));

% Report to the user
disp('Best permuted diamagnetic shifts:'); disp(d_shifts');
disp('Best permuted paramagnetic shifts:'); disp(p_shifts');
disp('PCS (theory, experiment):'); disp([pcs_theo pcs_expt]);
disp('Susceptibility tensor anisotropy (cubic Angstroms):'); disp(chi);
disp('Expected experimental chemical shifts:'); disp(total_theo);

end

% Consistency enforcement
function grumble(parameters)
if ~isfield(parameters,'hfcs')
    error('parameters.hfcs field is missing.');
end
if ~isfield(parameters,'isotopes')
    error('parameters.isotopes field is missing.');
end
if ~isfield(parameters,'spin_groups')
    error('parameters.spin_groups field is missing.');
end
if isfield(parameters,'nel')
    error('parameters.nel is obsolete: hyperfine tensors are now normalised per unpaired electron, remove the field.');
end
if ~isfield(parameters,'d_shifts')
    error('parameters.d_shifts field is missing.');
end
if ~isfield(parameters,'p_shifts')
    error('parameters.p_shifts field is missing.');
end
if ~isfield(parameters,'d_ambig')
    error('parameters.d_ambig field is missing.');
end
if ~isfield(parameters,'p_ambig')
    error('parameters.p_ambig field is missing.');
end
if ~iscell(parameters.spin_groups)||isempty(parameters.spin_groups)||...
   any(cellfun(@isempty,parameters.spin_groups),'all')
    error('each shift pair must have a nonempty spin group.');
end
ngroups=numel(parameters.spin_groups);
if ~isvector(parameters.d_shifts)||~isvector(parameters.p_shifts)||...
   numel(parameters.d_shifts)~=ngroups||numel(parameters.p_shifts)~=ngroups
    error('expected one diamagnetic and one paramagnetic shift per spin group.');
end
for field={'d_ambig','p_ambig'}
    groups=parameters.(field{1});
    if ~iscell(groups)||~isvector(groups)||isempty(groups)
        error('parameters.%s must be a nonempty cell vector.',field{1});
    end
    used=false(1,ngroups);
    for n=1:numel(groups)
        idx=groups{n};
        if ~isnumeric(idx)||~isreal(idx)||~isrow(idx)||isempty(idx)||...
           any(idx<1|idx>ngroups|idx~=fix(idx))
            error('parameters.%s must contain row vectors of valid spin group indices.',field{1});
        end
        if any(used(idx))||numel(unique(idx))~=numel(idx)
            error('spin group indices must be distinct within parameters.%s.',field{1});
        end
        used(idx)=true;
    end
end
end

% Shall I refuse my dinner because I do not fully understand the 
% process of digestion?
%
% Oliver Heaviside


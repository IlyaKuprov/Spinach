% Secular local-cluster Carr-Purcell electron echo at one orientation.
% Syntax:
%
%           [echo,local]=lcce_echo(spin_system,parameters)
%
% Parameters:
%
%    spin_system - output of lcce_compile()
%
%    parameters.orientation - 1-by-3 active ZYZ Euler angles in radians
%
%    parameters.times       - strictly increasing row of nonnegative
%                             total echo times in seconds
%
%    parameters.nloops      - positive integer number of ideal pi pulses
%
% Outputs:
%
%    echo  - row of normalised real echoes, including overlap corrections
%
%    local - proton-by-time array of raw nearest-cluster echoes (optional);
%            duplicate centres have unit rows. Bin these raw contributions
%            by the distance of the generating proton for distance analysis.
%
% Infinite-temperature, secular proton bath; electron-proton coupling is
% Sz*Iz only. A zero denominator in the raw-power representation gives NaN
% for that time; nonzero small denominators are not clipped or replaced.
% Average completed echoes over orientations, not the couplings.
%
% talos@spindynamics.org
%
% <https://spindynamics.org/wiki/index.php?title=lcce_echo.m>

function [echo,local]=lcce_echo(spin_system,parameters)

% Check consistency
grumble(spin_system,parameters);

% Project the declared electron-proton tensors onto the field
R=euler2dcm(parameters.orientation);
axis=R(3,:).';
xyz=vertcat(spin_system.inter.coordinates{2:end});
pairs=spin_system.inter.coupling.matrix;
ids=sort(reshape(cell2mat(pairs(:,1:2)),[],2),2);
hf=zeros(size(xyz,1),1);
hf(ids(:,2)-1)=cellfun(@(x)axis.'*x*axis,pairs(:,3));

% Compute the secular proton dipoles on the bonds needed by this family
bonds=spin_system.lcce.bonds;
delta=xyz(bonds(:,1),:)-xyz(bonds(:,2),:);
dist=vecnorm(delta,2,2);
dd=1e30*spin_system.tols.mu0*spin_system.tols.hbar*spin('1H')^2/(4*pi);
dd=dd*(1-3*((delta*axis)./dist).^2)./dist.^3;
D=sparse(bonds(:,1),bonds(:,2),dd,size(xyz,1),size(xyz,1));
D=D+D.';

% Accumulate absolute magnitudes in logs and preserve signs separately
times=parameters.times;
nloops=parameters.nloops;
sites=spin_system.lcce.sites;
powers=spin_system.lcce.powers;
centres=spin_system.lcce.centres;
log_echo=zeros(size(times));
negative=zeros(size(times));
valid=true(size(times));
if nargout>1
    local=ones(size(xyz,1),numel(times));
end

% Target one MiB per real pair-by-time array, with at least one pair per batch
rows=sites{2};
weights=powers{2};
block=max(1,floor(2^17/numel(times)));
for k=1:block:size(rows,1)

    % Evaluate analytical pair echoes, retaining even-power sign parity
    idx=k:min(k+block-1,size(rows,1));
    from=rows(idx,1);
    to=rows(idx,2);
    raw=lcce_pairs(hf(from)-hf(to),full(D(sub2ind(size(D),from,to))),times,nloops);
    log_echo=log_echo+sum(weights(idx).*log(abs(raw)),1);
    negative=negative+sum(mod(weights(idx),2).*(raw<0),1);
    valid=valid&~any((weights(idx)<0)&(raw==0),1);

    % Only nearest-pair generators contribute to the order-two radial bins
    if nargout>1&&numel(sites)==2
        keep=(centres(idx)>0);
        local(centres(idx(keep)),:)=raw(keep,:);
    end

end

% Evaluate each nonzero many-spin raw power only once
for k=3:numel(sites)

    % Keep only one layer of raw traces in memory at a time
    rows=sites{k};
    weights=powers{k};
    raw=zeros(size(rows,1),numel(times));
    for n=1:size(rows,1)
        ids=rows(n,:);
        raw(n,:)=lcce_cluster(hf(ids),full(D(ids,ids)),times,nloops);
    end

    % Apply the integer powers without regularising small raw modulations
    log_echo=log_echo+sum(weights.*log(abs(raw)),1);
    negative=negative+sum(mod(weights,2).*(raw<0),1);
    valid=valid&~any((weights<0)&(raw==0),1);
    if nargout>1&&k==numel(sites)
        local(centres,:)=raw;
    end

end

% Restore signs; a singular division has no finite numerical interpretation
echo=(-1).^mod(negative,2).*exp(log_echo);
echo(~valid)=NaN;

end

% Consistency enforcement
function grumble(spin_system,parameters)
if ~isstruct(spin_system)||~isfield(spin_system,'lcce')
    error('supply a spin system prepared by lcce_compile().');
end
if ~isstruct(parameters)||~isscalar(parameters)||...
   ~all(isfield(parameters,{'orientation','times','nloops'}))||...
   numel(fieldnames(parameters))~=3
    error('parameters must be a scalar structure with exactly the fields orientation, times, and nloops.');
end
if ~isnumeric(parameters.orientation)||~isreal(parameters.orientation)||...
   ~isequal(size(parameters.orientation),[1 3])||any(~isfinite(parameters.orientation))
    error('orientation must be a finite Euler triple in radians.');
end
if ~isnumeric(parameters.times)||~isreal(parameters.times)||...
   ~isrow(parameters.times)||isempty(parameters.times)||any(~isfinite(parameters.times))||...
   any(parameters.times<0)||any(diff(parameters.times)<=0)
    error('times must be an increasing row of finite nonnegative seconds.');
end
if ~isnumeric(parameters.nloops)||~isreal(parameters.nloops)||...
   ~isscalar(parameters.nloops)||~isfinite(parameters.nloops)||...
   parameters.nloops<1||parameters.nloops~=fix(parameters.nloops)
    error('nloops must be a positive integer.');
end
end


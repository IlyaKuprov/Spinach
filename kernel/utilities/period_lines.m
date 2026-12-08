% Resolves the complex line spectrum of a tick-sampled unitary period.
% The convention is signal(t)=sum(amplitude.*exp(-2i*pi*frequency*t)).
% Frequencies are in Hz, folded into [-N*rate/2,N*rate/2), where N
% is the number of ticks per period and rate is the positive rotor
% frequency. Sideband indices refer to the folded secular frequencies
% in [-rate/2,rate/2); the total frequency may wrap at the tick
% Nyquist. Syntax:
%
%   [frequency,amplitude,sideband]=period_lines(prefix,rate,rho,coil)
%
% Parameters:
%
%   prefix - row cell of equally spaced unitary prefixes, including
%            identity and the complete period
%
%   rate   - positive rotor rate in Hz
%
%   rho    - square initial density matrix
%
%   coil   - detection matrix of the same size, not necessarily Hermitian
%
% Outputs:
%
%   frequency - column of folded line frequencies, in Hz
%
%   amplitude - column of complex receiver amplitudes
%
%   sideband  - column of rotor-sideband indices
%
% Note: coincident amplitudes are summed, with no amplitude threshold.
%       A coincident group retains the sideband label of its first
%       sorted line.
%
% talos@spindynamics.org

function [frequency,amplitude,sideband]=period_lines(prefix,rate,rho,coil)

% Check consistency
grumble(prefix,rate,rho,coil);

% Find the period eigenphases and transform the density into the period basis
[V,T]=schur(full(prefix{end}),'complex');
phase=angle(diag(T));
rho=V'*rho*V;

% Tick times within one rotor period
count=numel(prefix)-1;
tick=(0:count-1)/(count*rate);

% Allocate the time-dependent detection matrix
dim=size(rho,1);
detection=complex(zeros(dim^2,count));

% Transform the receiver adjoint into the period basis at each tick boundary
for n=1:count
    U=prefix{n}*V;
    detector=U'*coil'*U;
    detection(:,n)=reshape(detector.',[],1);
end

% Convert eigenphase differences to folded secular frequencies
base=reshape(-(phase-phase.')*rate/(2*pi),[],1);
base=mod(base+rate/2,rate)-rate/2;

% Remove the folded secular phase before Fourier transforming micromotion
local=detection.*rho(:).*exp(2i*pi*base*tick);
amplitude=fftshift(ifft(local,[],2),2);

% Fold the rotor sidebands into the tick-sampled bandwidth
sideband=(-floor(count/2):ceil(count/2)-1).';
bandwidth=count*rate;
frequency=mod(base+rate*sideband.'+bandwidth/2,bandwidth)-bandwidth/2;

% Sort the lines by frequency
[frequency,order]=sort(frequency(:));

% Group coincident frequencies at the roundoff scale of the tick bandwidth
tolerance=32*eps(bandwidth);
group=cumsum([true;diff(frequency)>tolerance]);
first=[true;diff(group)>0];

% Combine the complex amplitudes in each group
amplitude=accumarray(group,amplitude(order));

% Keep the sideband and frequency of the first sorted line in each group
sideband=sideband(ceil(order(first)/dim^2));
frequency=frequency(first);

end

% Consistency enforcement
function grumble(prefix,rate,rho,coil)
if (~isnumeric(rate))||(~isreal(rate))||(~isscalar(rate))||...
   (~isfinite(rate))||(rate<=0)
    error('rate must be a real, finite, positive scalar.');
end
if ~iscell(prefix)||~isrow(prefix)||numel(prefix)<2
    error('Supply the identity and all propagated prefixes in a cell row.');
end
if ~isnumeric(rho)||~isnumeric(coil)||~ismatrix(rho)||...
   size(rho,1)~=size(rho,2)||~isequal(size(rho),size(coil))
    error('The initial state and detection matrix must have the same square dimensions.');
end
dim=size(rho,1);
if ~all(cellfun(@(x) isnumeric(x)&&isequal(size(x),[dim dim])&&...
                     norm(x'*x-eye(dim),'fro')<=32*numel(prefix)*dim*eps,prefix))
    error('The prefixes must be unitary matrices of the density matrix dimension.');
end
if norm(prefix{1}-eye(dim),'fro')>32*dim*eps
    error('The first prefix must be the identity.');
end
end



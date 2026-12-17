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
%   prefix - cell row of equally spaced single or double unitary matrices,
%            including the identity and the complete period
%
%   rate   - positive rotor rate in Hz
%
%   rho    - non-empty square numeric initial density matrix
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
%       sorted line. Two computed frequencies are compared at their working
%       precision, allowing half an ulp per operation for each frequency.
%
% Note: in dimension d, a complex dot product costs order d eps in roundoff,
%       and the Frobenius norm of a unitary is sqrt(d). Each product thus
%       contributes up to d squared eps at first order. Both factors in a
%       prefix Gram matrix accumulate tick products. The initial identity
%       has no products; one ulp per entry gives a Frobenius scale of d eps.
%
% talos@spindynamics.org
%
% <https://spindynamics.org/wiki/index.php?title=period_lines.m>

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
secular_freq=reshape(-(phase-phase.')*rate/(2*pi),[],1);
secular_freq=mod(secular_freq+rate/2,rate)-rate/2;

% Remove the folded secular phase before Fourier transforming micromotion
tick_signal=detection.*rho(:).*exp(2i*pi*secular_freq*tick);
amplitude=fftshift(ifft(tick_signal,[],2),2);

% Fold the rotor sidebands into the tick-sampled bandwidth
sideband=(-floor(count/2):ceil(count/2)-1).';
bandwidth=count*rate;
frequency=mod(secular_freq+rate*sideband.'+bandwidth/2,bandwidth)-bandwidth/2;

% Sort the lines by frequency
[frequency,order]=sort(frequency(:));

% Six operations convert and fold the phase gap; six more fold the sideband
tolerance=6*(eps(cast(2*rate,'like',frequency))+...
             eps(cast(bandwidth,'like',frequency)));

% Group coincident frequencies at the roundoff scale of the tick bandwidth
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
if (~iscell(prefix))||(~isrow(prefix))||(numel(prefix)<2)
    error(['prefix must be a cell row containing the identity '...
           'and tick products.']);
end
if (~isnumeric(rho))||(~isnumeric(coil))||(~ismatrix(rho))||isempty(rho)||...
   (size(rho,1)~=size(rho,2))||(~isequal(size(rho),size(coil)))
    error(['rho and coil must be non-empty numeric matrices '...
           'of equal square size.']);
end
dim=size(rho,1);
for n=1:numel(prefix)
    prop=prefix{n};
    if (~isfloat(prop))||(~isequal(size(prop),[dim dim]))
        error(['prefix matrices must be single or double '...
               'and the same size as rho.']);
    end
    gram_tol=(2*n-1)*dim^2*eps(class(prop));
    if ~(norm(prop'*prop-eye(dim),'fro')<=gram_tol)
        error('prefix must contain unitary propagators.');
    end
end
identity_tol=dim*eps(class(prefix{1}));
if norm(prefix{1}-eye(dim),'fro')>identity_tol
    error('the first matrix in prefix must be the identity.');
end
end


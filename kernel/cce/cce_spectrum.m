% Fourier transform of a declared stationary correlation. Syntax:
%
%   spectrum=cce_spectrum(times,correlation,parameters)
%
% Parameters:
%
%   times                              - strictly increasing column of sample
%                                        times in seconds
%
%   correlation                        - complex correlation matrix, one row
%                                        per time and one column per observable
%
%   parameters.spectrum.convention     - 'exp(+i*omega*t)'
%
%   parameters.spectrum.frequency_grid - angular frequencies in rad/s
%
%   parameters.spectrum.sidedness      - 'two-sided' or 'one-sided'; the latter
%                                        requires real even correlations and
%                                        doubles only nonzero frequencies
%
%   parameters.spectrum.window         - 'none' or 'hann', without window-power
%                                        renormalisation
%
%   parameters.spectrum.time_domain    - 'full' or 'positive'
%
%   parameters.spectrum.stationary     - must be true for positive-time
%                                        extension by C(-t)=conj(C(t))
%
%   parameters.spectrum.weights        - 'rectangle' uses uniform dt at every
%                                        sample for DFT Parseval; 'trapezoid'
%                                        gives the endpoints half weight
%
%   parameters.spectrum.modulation     - optional real column y on the original
%                                        time mesh
%
% Outputs:
%
%   spectrum - angular-frequency grid, transformed values, convention, and
%              quadrature metadata. With modulation, filter=|integral
%              y(t)exp(+i*omega*t)dt|^2 in seconds squared
%
% Note: Reality and evenness are tested with dimensionless residuals for each
%       correlation column separately. For one-sided integration against
%       spectrum.value, spectrum.frequency_weights includes both adjacent
%       half intervals at zero on the mirrored frequency grid.
%
% See also noise_correlation.
%
% ilya.kuprov@weizmann.ac.il
%
% <https://spindynamics.org/wiki/index.php?title=cce_spectrum.m>

function spectrum=cce_spectrum(times,correlation,parameters)

% Validate the transform convention, dimensional axes, and quadrature
grumble(times,correlation,parameters);
s=parameters.spectrum;
times=times(:);
omega=s.frequency_grid(:);
original_times=times;

% Extend only an explicitly declared stationary positive-time correlation
if strcmp(s.time_domain,'positive')
    times=[-flipud(times(2:end));times];
    correlation=[conj(flipud(correlation(2:end,:)));correlation];
end

% Construct quadrature and an explicitly unnormalised symmetric window
weights=quadrature(times,s.weights);
window=ones(size(times));
if strcmp(s.window,'hann')
    window=(1-cos(2*pi*(times-times(1))/(times(end)-times(1))))/2;
end
weighted=weights.*window.*correlation;
values=complex(zeros(numel(omega),size(correlation,2)));

% Evaluate directly without hidden FFT shifts or odd-length assumptions
for k=1:numel(omega)
    values(k,:)=exp(1i*omega(k)*times.')*weighted;
end

% Fold the spectrum and retain both half intervals at the undoubled DC point
freq_weights=quadrature(omega,'trapezoid');
if strcmp(s.sidedness,'one-sided')
    values(omega>0,:)=2*values(omega>0,:);
    if (omega(1)==0)&&(numel(omega)>1)
        freq_weights(1)=omega(2);
    end
end
spectrum=struct('omega',omega,'frequency_hz',omega/(2*pi),'value',values,...
                'convention',s.convention,'sidedness',s.sidedness,...
                'window',window,'time_weights',weights,'times',times,...
                'frequency_weights',freq_weights,...
                'normalization','C(0)=integral S(omega)domega/(2*pi)',...
                'units','correlation_units*seconds');

% Return the filter transform separately from any noise-model approximation
if isfield(s,'modulation')

    % Integrate the modulation to obtain the filter power
    w=quadrature(original_times,s.weights);
    filter=zeros(numel(omega),1);
    for k=1:numel(omega)
        filter(k)=abs(exp(1i*omega(k)*original_times.')*(w.*s.modulation(:)))^2;
    end
    spectrum.filter=filter;
    spectrum.filter_units='seconds^2';

end

end

% Generate endpoint-aware weights on uniform or nonuniform axes
function weights=quadrature(x,rule)
if isscalar(x)
    weights=0;
    return;
end
if strcmp(rule,'rectangle')
    weights=repmat((x(end)-x(1))/(numel(x)-1),size(x));
else
    weights=[x(2)-x(1);x(3:end)-x(1:end-2);x(end)-x(end-1)]/2;
end
end

% Enforce explicit stationary extensions and one-sided quantum restrictions
function grumble(times,correlation,parameters)
if ~isnumeric(times)||~isreal(times)||~isvector(times)||numel(times)<2||...
   any(~isfinite(times))||any(diff(times)<=0)||...
   ~isnumeric(correlation)||size(correlation,1)~=numel(times)||...
   any(~isfinite(correlation),'all')||~ismatrix(correlation)
    error('Finite increasing times and one correlation row per time are required.');
end
if ~isstruct(parameters)||~isfield(parameters,'spectrum')||...
   ~all(isfield(parameters.spectrum,{'convention','sidedness','window',...
                                   'frequency_grid','time_domain','weights'}))
    error('Explicit spectrum convention, sidedness, window, axes and weights are required.');
end
s=parameters.spectrum;
known={'frequency_grid','convention','window','weights','sidedness',...
       'time_domain','stationary','modulation'};
if ~isscalar(s)||~isempty(setdiff(fieldnames(s),known))
    error('cce:parameters','Unsupported spectrum option.');
end
if ~strcmp(s.convention,'exp(+i*omega*t)')||...
   ~ismember(s.sidedness,{'one-sided','two-sided'})||...
   ~ismember(s.window,{'none','hann'})||...
   ~ismember(s.time_domain,{'positive','full'})||...
   ~ismember(s.weights,{'trapezoid','rectangle'})
    error('Unsupported Fourier convention, sidedness, window, domain or quadrature.');
end
w=s.frequency_grid;
if ~isnumeric(w)||~isreal(w)||~isvector(w)||isempty(w)||...
   any(~isfinite(w))||any(diff(w)<=0)
    error('frequency_grid must be strictly increasing finite angular frequencies.');
end
if strcmp(s.time_domain,'positive')
    if ~isfield(s,'stationary')||~islogical(s.stationary)||...
       ~isscalar(s.stationary)||~s.stationary
        error('Positive-time extension requires scalar logical stationary=true.');
    end
    if times(1)~=0
        error('Positive-time stationary input must start at zero.');
    end
end
if strcmp(s.weights,'rectangle')&&...
   max(abs(diff(times)-mean(diff(times))))>100*eps*max(abs(times))
    error('Rectangle quadrature requires a uniform time grid.');
end
if strcmp(s.sidedness,'one-sided')
    scale=max(abs(correlation),[],1);
    scale(scale==0)=1;
    scaled=correlation./scale;
    if any(w<0)||any(max(abs(imag(scaled)),[],1)>100*eps)
        error('One-sided folding requires nonnegative frequencies and a real even correlation.');
    end
    if strcmp(s.time_domain,'full')&&...
       (norm(times(:)+flipud(times(:)),2)>100*eps*max(abs(times))||...
        any(max(abs(scaled-flipud(scaled)),[],1)>100*eps))
        error('Full-time one-sided input must have symmetric times and an even correlation.');
    end
end
if isfield(s,'modulation')&&(~isnumeric(s.modulation)||~isreal(s.modulation)||...
   ~isvector(s.modulation)||numel(s.modulation)~=numel(times)||any(~isfinite(s.modulation)))
    error('modulation must be a finite real vector on the original time mesh.');
end
end


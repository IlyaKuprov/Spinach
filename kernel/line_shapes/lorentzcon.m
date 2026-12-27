% Normalised Lorentzian function in magnetic resonance notation and 
% its convolution with a triangular function. Syntax:
%
%                   y=lorentzcon(offs,ampl,fwhm,x)
%
% Parameters:
%
%     offs - peak offset from zero - when this is a scalar,
%            a Lorentzian is returned; when this is a vector
%            with two elements, a convolution with a boxcar
%            function is returned; when this is a vector
%            with three elements, a convolution with a tri-
%            angular function is returned.
%
%     ampl - amplitude multiplier, scalar
%
%     fwhm - full width at half-maximum, scalar
%
%        x - argument, array of any dimension
%
% Outputs:
%
%        y - an array of values, same size as x 
%              
% ilya.kuprov@weizmann.ac.il
%
% <https://spindynamics.org/wiki/index.php?title=lorentzcon.m>

function y=lorentzcon(offs,ampl,fwhm,x)

% Check consistency
grumble(offs,ampl,fwhm,x);

% Match the MEX numeric conversions
offs=double(offs); ampl=double(ampl); fwhm=double(fwhm);
if isinteger(x), x=double(x); end

% Width parameter
gam=fwhm/2;

% Sort the offsets
offs=sort(offs(:),1,'ascend');

% Compare spacings on the Lorentzian half-width scale
sim_tol=sqrt(eps)*gam;

% Single offset or all vertices identical
if isscalar(offs)||(offs(end)-offs(1)<=sim_tol)

    % Just a Lorentzian curve
    y=(ampl/(pi*gam))./(1+((x-mean(offs))/gam).^2);

elseif numel(offs)==2

    % Convolve a Lorentzian with a boxcar between the two vertices
    y=(ampl/(pi*(offs(2)-offs(1))))*(atan2(offs(2)-x,gam)-atan2(offs(1)-x,gam));

elseif (offs(3)-offs(1)<=eps^(1/4)*gam)

    % Expand about the centroid before inverse squared gaps amplify roundoff
    gaps=(offs-offs(2))/gam;
    centre=mean(gaps);
    variance=sum((gaps-centre).^2)/12;
    profile=1./(1+((x-offs(2))/gam-centre).^2);
    y=(ampl/(pi*gam))*profile.*(1+variance*profile.*(3-4*profile));

elseif (offs(2)-offs(1)<=sim_tol)
    
    % Merge coincident vertices 1 and 2
    offs=[mean(offs(1:2)) offs(3)];
    
    % Lorentzian convolution with a right-angle triangle
    y=(2*ampl/pi)*((x-offs(2))/((offs(1)-offs(2))*(offs(1)-offs(2)))).*atan2(offs(1)-x,gam)+...
      (2*ampl/pi)*((offs(2)-x)/((offs(1)-offs(2))*(offs(1)-offs(2)))).*atan2(offs(2)-x,gam)+...
      ((ampl*gam/pi)/((offs(1)-offs(2))*(offs(1)-offs(2))))*log(((offs(1)-x).^2+gam^2)./((offs(2)-x).^2+gam^2));
    
elseif (offs(3)-offs(2)<=sim_tol)
    
    % Merge coincident vertices 2 and 3
    offs=[offs(1) mean(offs(2:3))];
    
    % Lorentzian convolution with a right-angle triangle
    y=(2*ampl/pi)*((offs(1)-x)/((offs(1)-offs(2))*(offs(1)-offs(2)))).*atan2(offs(1)-x,gam)+...
      (2*ampl/pi)*((x-offs(1))/((offs(1)-offs(2))*(offs(1)-offs(2)))).*atan2(offs(2)-x,gam)+...
      ((ampl*gam/pi)/((offs(1)-offs(2))*(offs(1)-offs(2))))*log(((offs(2)-x).^2+gam^2)./((offs(1)-x).^2+gam^2));
 
else

    % Lorentzian convolution with a general triangle
    y=(2*ampl/pi)*((offs(1)-x)/((offs(1)-offs(2))*(offs(1)-offs(3)))).*atan2(offs(1)-x,gam)+...
      (2*ampl/pi)*((x-offs(2))/((offs(1)-offs(2))*(offs(2)-offs(3)))).*atan2(offs(2)-x,gam)+...
      (2*ampl/pi)*((x-offs(3))/((offs(1)-offs(3))*(offs(3)-offs(2)))).*atan2(offs(3)-x,gam)+...
      ((ampl*gam/pi)/((offs(1)-offs(2))*(offs(1)-offs(3))))*log(((offs(2)-x).^2+gam^2)./((offs(1)-x).^2+gam^2))+...
      ((ampl*gam/pi)/((offs(1)-offs(3))*(offs(3)-offs(2))))*log(((offs(3)-x).^2+gam^2)./((offs(2)-x).^2+gam^2));

end

end

% Consistency enforcement
function grumble(offs,ampl,fwhm,x)
if (~isnumeric(offs))||(~isreal(offs))||...
   (~ismember(numel(offs),[1 2 3]))||any(~isfinite(offs(:)))
    error('offs must be a finite real vector with one, two, or three elements.');
end
if (~isnumeric(ampl))||(~isreal(ampl))||...
   (numel(ampl)~=1)||(~isfinite(ampl))
    error('ampl must be a finite real scalar.');
end
if (~isnumeric(x))||(~isreal(x))||any(~isfinite(x(:)))
    error('x must be an array of finite real numbers.');
end
if (~isnumeric(fwhm))||(~isreal(fwhm))||...
   (numel(fwhm)~=1)||(~isfinite(fwhm))||(fwhm<=0)
    error('fwhm must be a finite positive real number.');
end
end

% [...] the sexual revolution was the mockery of the century,
% because now women were giving to men for free what they used
% to have to marry us for.
%
% A feminist web site


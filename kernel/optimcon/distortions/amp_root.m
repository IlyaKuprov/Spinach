% Amplifier compression distortion model. Applies a saturating
% root-sigmoidal distortion to the waveform amplitude:
%
%                     y=x/(1+(x/a)^s)^(1/s)
%
% Treats odd channels of multi-channel waveform as X and even
% ones as Y components; the analytic Jacobian is returned for
% the vectorisation of the input array. Syntax:
%
%                 [w,J]=amp_root(w,sat_lvls,s)
%
% Parameters:
%
%    w         - waveform in rad/s nutation frequency units,
%                one time slice per column, and rows arran-
%                ged as XYXY... with respect to in-phase and
%                quadrature parts on each control channel
%
%    sat_lvls  - saturation levels beyond which the amplifi-
%                er cannot go, one value per X,Y pair in w,
%                giving the maximum output sqrt(X^2+Y^2)
%
%    s         - a vector of positive integers (one value per
%                X,Y pair in w) regulating the sharpness of
%                the transition from linear to saturating be-
%                haviour, a good starting choice is 4
%
% Outputs:
%
%    w         - distorted waveform in the same units and
%                layout as the input
%
%    J         - distortion Jacobian matrix with respect to
%                the vectorisation of the input, sparse
%
% u.rasulov@soton.ac.uk
% ilya.kuprov@weizmann.ac.il
%
% <https://spindynamics.org/wiki/index.php?title=amp_root.m>

function [w,J]=amp_root(w,sat_lvls,s)

% Check consistency
grumble(w,sat_lvls,s);

% Call the distortion function
if nargout<2

    % Plain call
    w=distort(w,sat_lvls,s);

else

    % Distortion call including Jacobian
    [w,J]=distort(w,sat_lvls,s);

end

end

% Actual distortion function
function [w_dist,J]=distort(w,sat_lvls,s)

% Preallocate output
w_dist=zeros(size(w),'like',w);
if nargout>1

    % Allocate storage for the sparse triplets
    rows=zeros(2*numel(w),1);
    cols=zeros(2*numel(w),1);
    vals=zeros(2*numel(w),1);
    jac_idx=0;

end

% Loop over channels
for n=1:(size(w,1)/2)

    % Loop over time points
    for k=1:size(w,2)

        % Get Cartesian components
        x=w(2*n-1,k); y=w(2*n,k);

        % Raise only the smaller-to-larger amplitude ratio to the power s
        amp=hypot(x,y);
        if amp<=sat_lvls(n)
            power_ratio=(amp/sat_lvls(n))^s(n);
            scale=(1+power_ratio)^(-1/s(n));
        else
            ratio=sat_lvls(n)/amp;
            power_ratio=ratio^s(n);
            scale=ratio*(1+power_ratio)^(-1/s(n));
        end

        % Apply radial compression
        w_dist(2*n-1,k)=scale*x;
        w_dist(2*n,k)=scale*y;

        % Fill the Cartesian Jacobian block
        if nargout>1

            % Resolve radial and tangential gains in the Cartesian frame
            if amp==0

                % The origin has unit gain in every direction
                jac_vals=[1; 0; 0; 1];

            else

                % Differentiate the compressed radius on either side of the knee
                radial=scale/(1+power_ratio);
                if amp>sat_lvls(n), radial=radial*power_ratio; end

                % Rotate the diagonal gain matrix
                ux=x/amp;
                uy=y/amp;
                cross_gain=(radial-scale)*ux*uy;
                jac_vals=[radial*ux^2+scale*uy^2; cross_gain; ...
                          cross_gain; radial*uy^2+scale*ux^2];

            end

            % Locate the sample in the vectorised waveform
            idx_x=2*n-1+size(w,1)*(k-1);
            idx_y=2*n+size(w,1)*(k-1);

            % Keep the sparse Jacobian triplets in host memory
            if isa(jac_vals,'gpuArray')
                jac_vals=gather(jac_vals);
            end

            % Append the four entries for this sample
            rows(jac_idx+(1:4))=[idx_x; idx_x; idx_y; idx_y];
            cols(jac_idx+(1:4))=[idx_x; idx_y; idx_x; idx_y];
            vals(jac_idx+(1:4))=jac_vals;
            jac_idx=jac_idx+4;

        end

    end

end

% Assemble the sparse Jacobian
if nargout>1
    J=sparse(rows,cols,vals,numel(w),numel(w));
end

end

% Consistency enforcement
function grumble(w,sat_lvls,s)
if (~isnumeric(w))||(~isreal(w))||(mod(size(w,1),2)~=0)
    error('w must be an array of reals with an even number of rows.');
end
if (~isnumeric(sat_lvls))||(~isreal(sat_lvls))||...
   (numel(sat_lvls)~=size(w,1)/2)||any(~isfinite(sat_lvls),'all')||...
   any(sat_lvls<=0,'all')
    error('sat_lvls must be a finite positive real array with one element per XY channel pair.');
end
if (~isnumeric(s))||(~isreal(s))||(numel(s)~=size(w,1)/2)||...
   any(mod(s,1)~=0,'all')||any(s<1,'all')
    error('s must be an array of positive integers with one element per XY channel pair.');
end
end

% Mathematicians are like Frenchmen: whatever you say to them
% they translate into their own language and forthwith it is
% something entirely different.
%
% Johann Wolfgang von Goethe


% Performs free induction decay apodisation. Supports free induction decays
% of any dimension. To satisfy Fourier transform symmetry requirements, the
% first elements of the FID in each dimension are divided by 2, except for
% singleton dimensions and those the user designates inactive. Syntax:
%
%                 fid=apodisation(spin_system,fid,winfuns)
%
% Arguments:
%
%     fid      - the free induction decay. The function expects a column
%                vector in the case of 1D FID, a 2D matrix with the time
%                origin located at the (1,1) corner point in the case of
%                a 2D FID, a 3D matrix with the time origin located at 
%                the (1,1,1) corner point in the case of a 3D FID, etc.
%
%     winfuns  - a cell array of window function specifications for each
%                dimension of the FID in the format {{spec},{spec},...},
%                omitting singleton dimensions. The following specifica-
%                tions are supported:
%
%         {}           - do nothing in this dimension
%
%         {'none'}     - no window function, but divide the first
%                        point by 2 to satisfy the Fourier trans-
%                        form symmetry requirement
%
%         {'crisp'}    - multiplied by cos(x)^8 half-bell. First 
%                        point has x=0, last point has x=pi/2.
%
%         {'exp',k}    - multiplied by exp(-k*x). First point has 
%                        x=0, last point has x=1.
%
%         {'gauss',k}  - multiplied by exp(-k*(x.^2)). First point 
%                        has x=0, last point has x=1.
%
%         {'cos'}      - multiplied by cos(x) half-bell. First po-
%                        int has x=0, last point has x=pi/2.
%
%         {'sin'}      - multiplied by sin(x) full bell. First po-
%                        int has x=0, last point has x=pi.
%
%         {'sqcos'}    - multiplied by cos(x).^2 half-bell. First 
%                        point has x=0, last point has x=pi/2.
%
%         {'sqsin'}    - multiplied by sin(x).^2 full bell. First 
%                        point has x=0, last point has x=pi.
%
%         {'kaiser',k} - multiplied by a Kaiser function with the 
%                        side lobe attenuation factor k. The peak 
%                        of the Kaiser function is in the middle 
%                        of the FID.
%
%         {'bad-z1',k} - emulation of a misset Z1 shim, k is a di-
%                        mensionless constant proportional to the
%                        shim current, a good guess for 1H NMR at
%                        600 MHz is 10.
%
%         {'bad-z2',k} - emulation of a misset Z2 shim, k is a di-
%                        mensionless constant proportional to the
%                        shim current, a good guess for 1H NMR at
%                        600 MHz is 40.
%                        
%     fp_half  - set to false() to disable dividing of the first points
%                by 2, this is needed when multiple window functions are
%                applied to the same dimension one after another
%
% Outputs:
%
%     fid   - apodised free induction decay
%
% ilya.kuprov@weizmann.ac.il
%
% <https://spindynamics.org/wiki/index.php?title=apodisation.m>

function fid=apodisation(spin_system,fid,winfuns,fp_half)

% Check consistency
grumble(fid,winfuns);

% Default is to halve first points
if ~exist('fp_half','var'), fp_half=true(); end

% Find non-singleton dimensions
rel_dims=find(size(fid)>1);

% Exclude inactive dimensions
act_dims=~cellfun(@isempty,winfuns);
winfuns=winfuns(act_dims); rel_dims=rel_dims(act_dims);

% Factors of 2
if fp_half

    % Halve the first point along each selected dimension
    for dim=rel_dims

        % Index first points along each dimension
        idx=repmat({':'},1,ndims(fid)); idx{dim}=1;

        % FFT symmetry requirement
        fid(idx{:})=fid(idx{:})/2;

        % Report to the user
        report(spin_system,['FID dimension ' num2str(dim) ...
                            ', all first points divided by 2']);

    end

end

% Window functions
for n=1:numel(rel_dims)

    % Get dimension and its point count
    dim=rel_dims(n); npts=size(fid,dim);

    % Build window function
    switch winfuns{n}{1}

        case 'none'

            % Leave the signal unchanged
            wf=ones(npts,1);

        case 'crisp'

            % Use the eighth power of a cosine
            x=linspace(0,pi/2,npts);
            wf=cos(x(:)).^8;

        case 'exp'

            % Exponential decay
            x=linspace(0,1,npts);
            k=winfuns{n}{2};
            wf=exp(-k*x(:));

        case 'gauss'

            % Gaussian decay
            x=linspace(0,1,npts);
            k=winfuns{n}{2};
            wf=exp(-k*(x(:).^2));

        case 'cos'

            % Cosine taper
            x=linspace(0,pi/2,npts);
            wf=cos(x(:));

        case 'sin'

            % Sine bell
            x=linspace(0,pi,npts);
            wf=sin(x(:));

        case 'sqcos'

            % Squared cosine taper
            x=linspace(0,pi/2,npts);
            wf=cos(x(:)).^2;

        case 'sqsin'

            % Squared sine bell
            x=linspace(0,pi,npts);
            wf=sin(x(:)).^2;

        case 'kaiser'

            % Kaiser window
            k=winfuns{n}{2};
            wf=kaiser(npts,k);

        case 'bad-z1'

            % For all ye lazy PhD students out there
            x=linspace(0,1,npts); x=transpose(x(2:end));
            wf=sinc(x*winfuns{n}{2});

            % Avoid the singularity
            wf=[1; wf]; %#ok<AGROW>

        case 'bad-z2'

            % Well burn my papers and call me a teaching fellow: 
            % turns out we need this too, you sloppy muppets
            wf=ones(npts,1);
            if winfuns{n}{2}~=0

                % Scale the time axis by the Z2 shim strength
                x=sqrt(linspace(0,1,npts)*winfuns{n}{2});

                % Evaluate the Fresnel quotient away from the origin
                parfor k=2:npts
                    wf(k)=(fresnelc(x(k))+1i*fresnels(x(k)))/x(k);
                end

            end

        otherwise

            % Complain and bomb out
            error(['window function type ' winfuns{n}{1} ...
                ' is not implemented.']);

    end

    % Apply in the active dimension
    idx=ones(1,ndims(fid)); idx(dim)=npts;
    fid=fid.*reshape(wf,idx);

    % Report to the user
    report(spin_system,['FID dimension ' num2str(dim) ', '...
                        winfuns{n}{1} ' window function applied.']);

end

end

% Consistency enforcement
function grumble(fid,winfuns)
if ~isnumeric(fid)
    error('fid must be a numeric array.');
end
if ~iscell(winfuns)
    error('winfuns must be a cell array.');
end
if numel(winfuns)~=nnz(size(fid)>1)
    error('winfuns must have one element per non-singleton dimension of fid.');
end
for n=1:numel(winfuns)
    if ~iscell(winfuns{n})
        error('elements of winfuns must be cell arrays.');
    end
    if isempty(winfuns{n})
        continue;
    end
    if (~ischar(winfuns{n}{1}))||...
       (~ismember(winfuns{n}{1},{'none','crisp','exp','gauss','cos','sin',...
                                  'sqcos','sqsin','kaiser','bad-z1','bad-z2'}))
        error('window function type is not supported.');
    end
    if ismember(winfuns{n}{1},{'exp','gauss','kaiser','bad-z1','bad-z2'})
        if (numel(winfuns{n})~=2)||(~isnumeric(winfuns{n}{2}))||...
           (~isreal(winfuns{n}{2}))||(~isscalar(winfuns{n}{2}))||...
           (~isfinite(winfuns{n}{2}))
            error('window function parameter must be a finite real scalar.');
        end
    elseif numel(winfuns{n})~=1
        error('this window function does not take parameters.');
    end
end
end

% I have had my results for a long time, but I do not yet
% know how I am to arrive at them.
% 
% Carl Friedrich Gauss


% Translates a stationary 3D velocity field and a diffusion tensor
% field into a Fokker-Planck evolution generator. Syntax:
%
%                F=v2fplanck(spin_system,parameters)
%
% Parameters:
%
%   parameters.u       - X components of the velocity vectors
%                        for each voxel in the sample, m/s;
%                        a scalar specifies spatially uni-
%                        form flow along X
%
%   parameters.v       - Y components of the velocity vectors
%                        for each voxel in the sample, m/s;
%                        a scalar specifies spatially uni-
%                        form flow along Y
%
%   parameters.w       - Z components of the velocity vectors
%                        for each voxel in the sample, m/s;
%                        a scalar specifies spatially uni-
%                        form flow along Z
%
%   parameters.diff    - diffusion coefficient or 3x3 tensor, m^2/s
%                        for situations when this parameter is the 
%                        same in every voxel
%
%   parameters.dxx     - Cartesian components of the diffusion
%   parameters.dxy       tensor for each voxel of the sample
%        ...
%   parameters.dzz
%
%   parameters.dims    - dimensions of the 3D box, meters
%
%   parameters.npts    - number of points in each dimension
%                        of the 3D box
%
%   parameters.deriv   - {'fourier'} uses Fourier diffe-
%                        rentiation matrices; {'period',n}
%                        requests n-point central finite-
%                        difference matrices with periodic
%                        boundary conditions. For masked finite-volume
%                        diffusion use {'faces','reflecting'} or
%                        {'faces','periodic'}, parameters.mask (logical
%                        [X Y Z] voxels), and parameters.diff (m^2/s,
%                        one coefficient or one per chemical substance).
%                        This discretisation has no advection.
%
% Outputs:
%
%   F - spatial dynamics generator
%
% Note: the direct product order is Z(x)Y(x)X(x)Spin, this cor-
%       responds to a column-wise vectorisation of a 3D array
%       with dimensions ordered as [X Y Z].
%
% Note: Constant diagonal diffusivities use direct second
%       derivatives. Mixed and variable terms use products
%       of first derivatives, which annihilate alternating
%       modes on even periodic grids.
%
% Note: Fourier/polyadic output is action-only and cannot be
%       inflated. Disable polyadics to obtain a sparse matrix;
%       finite-difference polyadics remain materialisable.
%
% a.j.allami@soton.ac.uk
% ilya.kuprov@weizmann.ac.il
%
% <https://spindynamics.org/wiki/index.php?title=v2fplanck.m>

function F=v2fplanck(spin_system,parameters)

% Check consistency
grumble(spin_system,parameters);

% Lift the masked face-flux Laplacian onto the chemical substance blocks
if strcmp(parameters.deriv{1},'faces')

    % Each open face exchanges magnetisation at its substance diffusivity
    spacing=parameters.dims./parameters.npts;
    D=voxel_laplacian(parameters.mask,spacing,parameters.deriv{2});
    spn_dim=spin_system.bas.offsets(end);
    if isscalar(parameters.diff)
        rates=opium(spn_dim,parameters.diff);
    else
        rates=repelem(parameters.diff,diff(spin_system.bas.offsets));
        rates=spdiags(rates.',0,spn_dim,spn_dim);
    end

    % Keep the spatial and spin factors separate in polyadic mode
    F=polyadic({{1i*D,rates}});
    if ~ismember('polyadic',spin_system.sys.enable)
        F=inflate(F);
    end
    return

end

% Get translation generators
[Fx,Fy,Fz]=hydrodynamics(spin_system,parameters);

% Count voxels
nvoxels=prod(parameters.npts);

% Default is no flow on X
if ~isfield(parameters,'u'), parameters.u=0; end

% Flow in X direction
if isscalar(parameters.u)

    % Uniform flow on X
    F=parameters.u*Fx;
    
else

    % Non-uniform flow on X
    F=spdiags(Fx*parameters.u(:),0,nvoxels,nvoxels)+...
      spdiags(parameters.u(:),0,nvoxels,nvoxels)*Fx;
    
end

% Diagonal diffusion along each active axis
directions={Fx,Fy,Fz};
fields={'dxx','dyy','dzz'};
for n=1:numel(parameters.npts)

    % Read the corresponding tensor component
    if isfield(parameters,'diff')
        if isscalar(parameters.diff)
            coeff=parameters.diff;
        else
            coeff=parameters.diff(n,n);
        end
    elseif isfield(parameters,fields{n})
        coeff=parameters.(fields{n});
    else
        continue
    end

    % Retain the flux form for spatially varying diffusivity
    if ~all(coeff(:)==coeff(1))
        F=F-1i*directions{n}*spdiags(coeff(:),0,nvoxels,nvoxels)*directions{n};
        continue
    end

    % Differentiate twice directly to retain the Nyquist mode
    count=parameters.npts(n);
    extent=parameters.dims(n);
    if strcmp(parameters.deriv{1},'period')
        D=fdmat(count,parameters.deriv{2},2)*(count/extent)^2;
    else
        [~,D]=fourdif(spin_system,count,2);
        D=(2*pi/extent)^2*D;
    end

    % Lift the derivative in Z, Y, X order
    cores=cell(1,numel(parameters.npts));
    for k=1:numel(cores)
        cores{k}=opium(parameters.npts(k),1);
    end
    cores{n}=D;
    D=polyadic({fliplr(cores)});
    if ~ismember('polyadic',spin_system.sys.enable), D=inflate(D); end
    F=F+1i*coeff(1)*D;

end

% Include the second spatial dimension
if numel(parameters.npts)>1

    % Default is no flow on Y
    if ~isfield(parameters,'v'), parameters.v=0; end

    % Flow in Y direction
    if isscalar(parameters.v)

        % Add uniform flow on Y
        F=F+parameters.v*Fy;
        
    else

        % Add non-uniform flow on Y
        F=F+spdiags(Fy*parameters.v(:),0,nvoxels,nvoxels)+...
            spdiags(parameters.v(:),0,nvoxels,nvoxels)*Fy;
        
    end
    
    % Mixed diffusion terms in XY
    if isfield(parameters,'diff')&&(~isscalar(parameters.diff))
        F=F-1i*parameters.diff(1,2)*Fx*Fy;
        F=F-1i*parameters.diff(2,1)*Fy*Fx;
    end

    % Non-uniform diffusion in XY 
    if all(isfield(parameters,{'dxx','dxy','dyx','dyy'}))

        % Update non-uniform diffusion to XY
        F=F-1i*(Fx*spdiags(parameters.dxy(:),0,nvoxels,nvoxels)*Fy+...
                Fy*spdiags(parameters.dyx(:),0,nvoxels,nvoxels)*Fx);
    
    end
    
end

% When sample has Z dimension
if numel(parameters.npts)>2

    % Default is no flow on Z
    if ~isfield(parameters,'w'), parameters.w=0; end

    % Flow in Z direction
    if isscalar(parameters.w)

        % Add uniform flow on Z
        F=F+parameters.w*Fz;
        
    else

        % Add non-uniform flow on Z
        F=F+spdiags(Fz*parameters.w(:),0,nvoxels,nvoxels)+...
            spdiags(parameters.w(:),0,nvoxels,nvoxels)*Fz;
        
    end
    
    % Mixed diffusion terms in XYZ
    if isfield(parameters,'diff')&&(~isscalar(parameters.diff))

        % Couple Z to both in-plane directions
        F=F-1i*parameters.diff(1,3)*Fx*Fz;
        F=F-1i*parameters.diff(3,1)*Fz*Fx;
        F=F-1i*parameters.diff(2,3)*Fy*Fz;
        F=F-1i*parameters.diff(3,2)*Fz*Fy;

    end

    % Non-uniform diffusion in XYZ
    if all(isfield(parameters,{'dxx','dxy','dxz',...
                               'dyx','dyy','dyz',...
                               'dzx','dzy','dzz'}))

        % Update non-uniform diffusion to XYZ
        F=F-1i*(Fx*spdiags(parameters.dxz(:),0,nvoxels,nvoxels)*Fz+...
                Fy*spdiags(parameters.dyz(:),0,nvoxels,nvoxels)*Fz+...
                Fz*spdiags(parameters.dzx(:),0,nvoxels,nvoxels)*Fx+...
                Fz*spdiags(parameters.dzy(:),0,nvoxels,nvoxels)*Fy);
    
    end
    
end

% Clean up the array
F=clean_up(spin_system,F,spin_system.tols.liouv_zero);

% Kron up with the spin
spn_dim=spin_system.bas.offsets(end);
F=kron(F,opium(spn_dim,1));

end

% Consistency enforcement
function grumble(spin_system,parameters)
if ~isfield(parameters,'npts')
    error('the number of points in the spatial grid must be specified in parameters.npts field.');
end
if (~isnumeric(parameters.npts))||(~isreal(parameters.npts))||...
   (~isrow(parameters.npts))||any(parameters.npts<1)||...
   (numel(parameters.npts)>3)||any(mod(parameters.npts,1)~=0)
    error('parameters.npts must be a 1, 2 or 3-element row vector of positive integers.');
end
if ~isfield(parameters,'dims')
    error('sample dimensions must be specified in parameters.dims field.');
end
if (~isnumeric(parameters.dims))||(~isrow(parameters.dims))||(~isreal(parameters.dims))||...
   (any(~isfinite(parameters.dims)))||any(parameters.dims<=0)
    error('parameters.dims must be a row vector of finite positive real numbers.');
end
if numel(parameters.dims)~=numel(parameters.npts)
    error('the number of elements in parameters.dims and parameters.npts must be the same.');
end
if ~isfield(parameters,'deriv')
    error('differentiation method must be specified in parameters.deriv variable.');
end
if (~iscell(parameters.deriv))||(numel(parameters.deriv)<1)||(numel(parameters.deriv)>2)
    error('parameters.deriv must be a cell array with one or two elements');
end
if (~ischar(parameters.deriv{1}))||(~ismember(parameters.deriv{1},{'period','fourier','faces'}))
    error('the first element of parameters.deriv must be ''period'', ''fourier'', or ''faces''.');
end
if strcmp(parameters.deriv{1},'faces')
    if (numel(parameters.deriv)~=2)||(~ismember(parameters.deriv{2},{'reflecting','periodic'}))
        error('face fluxes require a reflecting or periodic box boundary.');
    end
    if (numel(parameters.npts)~=3)||(~isequal(size(parameters.mask,1:3),parameters.npts))
        error('the voxel mask must match all three grid dimensions.');
    end
    if any(isfield(parameters,{'u','v','w','dxx','dxy','dxz','dyx','dyy','dyz','dzx','dzy','dzz'}))
        error('face fluxes support isotropic diffusion without advection.');
    end
    if (~isa(parameters.diff,'double'))||(~isreal(parameters.diff))||(~isrow(parameters.diff))||...
       ((~isscalar(parameters.diff))&&(numel(parameters.diff)~=spin_system.bas.nsubst))||...
       any(~isfinite(parameters.diff))||any(parameters.diff<0)
        error('supply a nonnegative diffusivity or one diffusivity per substance.');
    end
    return
end
if isfield(parameters,'diff')&&any(isfield(parameters,...
   {'dxx','dxy','dxz','dyx','dyy','dyz','dzx','dzy','dzz'}))
    error('specify either parameters.diff, or parameters.d**, but not both.');
end
if isscalar(parameters.npts)
    if isfield(parameters,'v')||isfield(parameters,'w')
        error('parameters.v,w do not apply to one-dimensional samples.');
    end
    if any(isfield(parameters,{'dxy','dxz','dyx','dyy','dyz','dzx','dzy','dzz'}))
        error('parameters.dxy,dxz,dyx,dyy,dyz,dzx,dzy,dzz do not apply to one-dimensional samples.');
    end
    if isfield(parameters,'u')
        if (~isa(parameters.u,'double'))||(~isreal(parameters.u))||...
           (~iscolumn(parameters.u))||any(~isfinite(parameters.u))
            error('parameters.u must be a real double-precision column vector.');
        end
        if (~isscalar(parameters.u))&&(numel(parameters.u)~=parameters.npts)
            error('the number of elements in parameters.u must be equal to parameters.npts');
        end
    end
    if isfield(parameters,'dxx')
        if (~isnumeric(parameters.dxx))||(~isreal(parameters.dxx))||(~iscolumn(parameters.dxx))||...
           any(~isfinite(parameters.dxx))||any(parameters.dxx<0)
            error('parameters.dxx must be a non-negative real column vector.');
        end
        if numel(parameters.dxx)~=parameters.npts
            error('parameters.dxx must contain one value per voxel.');
        end
    end
end
if numel(parameters.npts)==2
    if isfield(parameters,'w')
        error('parameters.w does not apply to two-dimensional samples.');
    end
    if any(isfield(parameters,{'dxz','dyz','dzx','dzy','dzz'}))
        error('parameters.dxz,dyz,dzx,dzy,dzz do not apply to two-dimensional samples.');
    end
    if isfield(parameters,'u')
        if (~isa(parameters.u,'double'))||(~isreal(parameters.u))||any(~isfinite(parameters.u(:)))||...
           ((~isscalar(parameters.u))&&(~isequal(size(parameters.u),parameters.npts)))
            error(['parameters.u must be a finite real double-precision scalar or array of dimension ' num2str(parameters.npts)]);
        end
    end
    if isfield(parameters,'v')
        if (~isa(parameters.v,'double'))||(~isreal(parameters.v))||any(~isfinite(parameters.v(:)))||...
           ((~isscalar(parameters.v))&&(~isequal(size(parameters.v),parameters.npts)))
            error(['parameters.v must be a finite real double-precision scalar or array of dimension ' num2str(parameters.npts)]);
        end
    end
    for n={'dxx','dxy','dyx','dyy'}
        if isfield(parameters,n{1})
            d=getfield(parameters,n{1}); %#ok<GFLD>
            if (~isnumeric(d))||(~isreal(d))||any(size(d)~=parameters.npts)||...
                any(~isfinite(d(:)))
                error(['parameters.' n{1} ' must be a real array of dimension ' num2str(parameters.npts)]);
            end
        end
    end
    if any(isfield(parameters,{'dxx','dxy','dyx','dyy'}))&&...
       (~all(isfield(parameters,{'dxx','dxy','dyx','dyy'})))
        error('parameters.dxx,dxy,dyx,dyy must be specified simultaneously.');
    end
    if all(isfield(parameters,{'dxx','dxy','dyx','dyy'}))
        sym_scl=max(max(abs(parameters.dxy(:))),max(abs(parameters.dyx(:))));
        if max(abs(parameters.dxy(:)-parameters.dyx(:)))>1e-10*max(sym_scl,eps())
            error('the diffusion tensor field must be symmetric at every voxel.');
        end
        d_off=(parameters.dxy+parameters.dyx)/2;
        d_ten=reshape([parameters.dxx(:) d_off(:) d_off(:) parameters.dyy(:)]',...
                      [2 2 numel(d_off)]); d_eig=pageeig(d_ten);
        if any(min(d_eig,[],1)<-20*eps()*max(abs(d_eig),[],1),'all')
            error('the diffusion tensor field must be positive semidefinite at every voxel.');
        end
    end
end
if (numel(parameters.npts)==3)
    if isfield(parameters,'u')
        if (~isa(parameters.u,'double'))||(~isreal(parameters.u))||any(~isfinite(parameters.u(:)))||...
           ((~isscalar(parameters.u))&&(~isequal(size(parameters.u),parameters.npts)))
            error(['parameters.u must be a finite real double-precision scalar or array of dimension ' num2str(parameters.npts)]);
        end
    end
    if isfield(parameters,'v')
        if (~isa(parameters.v,'double'))||(~isreal(parameters.v))||any(~isfinite(parameters.v(:)))||...
           ((~isscalar(parameters.v))&&(~isequal(size(parameters.v),parameters.npts)))
            error(['parameters.v must be a finite real double-precision scalar or array of dimension ' num2str(parameters.npts)]);
        end
    end
    if isfield(parameters,'w')
        if (~isa(parameters.w,'double'))||(~isreal(parameters.w))||any(~isfinite(parameters.w(:)))||...
           ((~isscalar(parameters.w))&&(~isequal(size(parameters.w),parameters.npts)))
            error(['parameters.w must be a finite real double-precision scalar or array of dimension ' num2str(parameters.npts)]);
        end
    end
    for n={'dxx','dxy','dxz','dyx','dyy','dyz','dzx','dzy','dzz'}
        if isfield(parameters,n{1})
            d=getfield(parameters,n{1}); %#ok<GFLD>
            if (~isnumeric(d))||(~isreal(d))||any(size(d)~=parameters.npts)||...
                any(~isfinite(d(:)))
                error(['parameters.' n{1} ' must be a real array of dimension ' num2str(parameters.npts)]);
            end
        end
    end
    if any(isfield(parameters,{'dxx','dxy','dxz','dyx','dyy','dyz','dzx','dzy','dzz'}))&&...
       (~all(isfield(parameters,{'dxx','dxy','dxz','dyx','dyy','dyz','dzx','dzy','dzz'})))
        error('parameters.dxx,dxy,dxz,dyx,dyy,dyz,dzx,dzy,dzz must be specified simultaneously.');
    end
    if all(isfield(parameters,{'dxx','dxy','dxz','dyx','dyy','dyz','dzx','dzy','dzz'}))
        sym_scl=max([abs(parameters.dxy(:)); abs(parameters.dyx(:)); abs(parameters.dxz(:));
                     abs(parameters.dzx(:)); abs(parameters.dyz(:)); abs(parameters.dzy(:))]);
        sym_gap=max([abs(parameters.dxy(:)-parameters.dyx(:));
                     abs(parameters.dxz(:)-parameters.dzx(:));
                     abs(parameters.dyz(:)-parameters.dzy(:))]);
        if sym_gap>1e-10*max(sym_scl,eps())
            error('the diffusion tensor field must be symmetric at every voxel.');
        end
        s12=(parameters.dxy(:)+parameters.dyx(:))/2; m11=parameters.dxx(:);
        s13=(parameters.dxz(:)+parameters.dzx(:))/2; m22=parameters.dyy(:);
        s23=(parameters.dyz(:)+parameters.dzy(:))/2; m33=parameters.dzz(:);
        d_ten=reshape([m11 s12 s13 s12 m22 s23 s13 s23 m33]',[3 3 numel(m11)]);
        d_eig=pageeig(d_ten);
        if any(min(d_eig,[],1)<-20*eps()*max(abs(d_eig),[],1),'all')
            error('the diffusion tensor field must be positive semidefinite at every voxel.');
        end
    end
end
if isfield(parameters,'diff')
    if (~isnumeric(parameters.diff))||(~isreal(parameters.diff))||...
       any(~isfinite(parameters.diff(:)))
        error('parameters.diff must be a finite real scalar or matrix.');
    end
    if isscalar(parameters.diff)
        if parameters.diff<0
            error('parameters.diff must be non-negative.');
        end
    else
        if norm(parameters.diff-parameters.diff','fro')>1e-10*norm(parameters.diff,'fro')
            error('parameters.diff matrix must be symmetric.');
        end
        if any(eig(parameters.diff,'vector')<0)
            error('parameters.diff matrix must have non-negative eigenvalues.');
        end
    end
end
if strcmp(parameters.deriv{1},'period')
    if numel(parameters.deriv)~=2
        error('periodic differentiation requires a stencil size in the second element of parameters.deriv.');
    end
    if (~isnumeric(parameters.deriv{2}))||(~isreal(parameters.deriv{2}))||...
       (numel(parameters.deriv{2})~=1)||mod(parameters.deriv{2},1)||...
       (parameters.deriv{2}<1)
        error('stencil size in the second element of parameters.deriv must be a positive integer.');
    end
    if parameters.deriv{2}>7
        error('differentiation stencil size greater than 7 is not a good idea - use a bigger grid.');
    end
end
if strcmp(parameters.deriv{1},'fourier')
    if numel(parameters.deriv)>1
        error('stencil size parameter does not apply to Fourier differentiation.');
    end
end
if any(parameters.npts<10)
    error('a spatial grid with fewer than 10 points is not a good idea - use a bigger grid.');
end
end

% "He's spending a year dead for tax reasons."
%
% Douglas Adams, The Hitchhiker's Guide to the Galaxy


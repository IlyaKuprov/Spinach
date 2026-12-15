% Synthetic proton CRAZED projection of an 8-by-10 mm water cylinder
% with an off-centre 2 mm axial bore, a uniform coil, and no magnetic
% susceptibility contrast. Finite rectangular lobes wind one and two
% turns per mm, with hard X pulses before each lobe. The single-species
% Bloch reduction evolves diffusion, relaxation, and dipolar torque
% during both lobes and the 30 ms build-up. Instantaneous Cartesian
% encoding at the end gives a 64-by-64 projection over a 12 mm FOV.
% Water parameters follow https://doi.org/10.1063/1.3116107.
%
%             [kspace,img,profile,psf,signal]=ddf_bore_image(npts,steps)
%
% Parameters:
%
%    npts    - 1-by-3 voxel counts covering the 8-by-8-by-10 mm box;
%              e.g. [48 48 60], first index along X
%    steps   - 1-by-3 positive substep counts for the two 2 ms lobes
%              and subsequent 30 ms build-up, e.g. [32 64 30]
%
% Outputs:
%
%    kspace  - centred 64-by-64-by-2 complex raw Fourier integrals
%              of Mx-i*My in A m^2 (axial and oblique preparation)
%    img     - centred images in integrated single-pulse signal units
%              per pixel, including the rectangular voxel aperture
%    profile - complex X profiles at Y=0 in those same units
%    psf     - central continuous point-response cut along X, at
%              (-256:256)/8 image pixels, normalised to unit peak
%    signal  - complex transverse magnetisation in A/m at the end of
%              each shot, prod(npts)-by-2, before Fourier encoding
%
% talos@spindynamics.org

function [kspace,img,profile,psf,signal]=ddf_bore_image(npts,steps)

% Check the input grid before constructing coordinates
if (~isa(npts,'double'))||(~isequal(size(npts),[1 3]))||(~isreal(npts))||...
   (any(~isfinite(npts(:))))||(any(npts(:)~=fix(npts(:))))||(any(npts(:)<=0))
    error('npts must be a 1-by-3 double row of positive integers.');
end

% Voxelise the cylinder with an empty bore at X=2 mm
spacing=[8 8 10]*1e-3./npts;
axes_m=cell(1,3);
for n=1:3
    axes_m{n}=((1:npts(n))-(npts(n)+1)/2)*spacing(n);
end
[x,y,z]=ndgrid(axes_m{:});
mask=(x.^2+y.^2<0.004^2)&((x-0.002).^2+y.^2>0.001^2);

% Doped water at the Barros operating point
sys.isotopes={'1H'};
sys.magnet=9.4;
constants=spin_constants();
inter.magnetisation=1/(spin('1H')*constants.mu0*0.098);
inter.relaxation={'t1_t2'};
inter.rlx_keep='diagonal';
inter.equilibrium='zero';
inter.r1_rates={1/0.288};
inter.r2_rates={1/0.250};

% The Bloch reduction needs the physical system but no Liouville basis
spin_system=create(sys,inter);

% Specify the water phantom, finite gradient areas, and build-up interval
parameters.diff=2.15e-9;
parameters.mask=mask;
parameters.spacing=spacing;
parameters.gradient_areas=2*pi*[1 2]/(spin_system.inter.gammas(1)*1e-3);
parameters.duration=[0.002 0.002 0.030];
parameters.steps=steps;

% Prepare axial and oblique gratings in the same cylinder
parameters.positions=[z(:) (x(:)+z(:))/sqrt(2)];
signal=crazed_bloch(spin_system,parameters);

% Integrate the piecewise-constant voxel model over the readout moments
freq=(-32:31)'/0.012;
encode_x=exp(-2i*pi*freq*axes_m{1}).*sinc(freq*spacing(1));
encode_y=exp(-2i*pi*freq*axes_m{2}).*sinc(freq*spacing(2));
kspace=zeros(64,64,2);
for n=1:2

    % Fourier encode the projected transverse moment in physical units
    density=reshape(signal(:,n),npts);
    kspace(:,:,n)=prod(spacing)*encode_x*sum(density,3)*encode_y.';

end

% Reconstruct on centred pixels and refer both shots to one hard X pulse
reference=1i*spin_system.inter.magnetisation*nnz(mask)*prod(spacing);
img=fftshift(fftshift(ifft2(ifftshift(ifftshift(kspace,1),2)),1),2)/reference;
profile=reshape(img(:,33,:),64,2);
psf=mean(exp(2i*pi*(-256:256)'*(-32:31)/(8*64)),2);

% Display the absolute projection on the common single-pulse scale
if nargout==0

    % Compare the two grating orientations side by side
    kfigure();
    titles={'Axial grating','Oblique grating'};
    for n=1:2

        % Show the magnitude image in millimetres
        subplot(1,2,n);
        imagesc((-32:31)*12/64,(-32:31)*12/64,abs(img(:,:,n)).');
        axis xy equal tight;
        kxlabel('X, mm');
        kylabel('Y, mm');
        ktitle(titles{n});
        colorbar();

    end

end

end


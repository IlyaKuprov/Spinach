% Test: kernel/ddf_tracer | Two-isotope DDF
% Heteronuclear tracer, reciprocal feedback, and transport tests. Syntax:
%
%                         result=test_ddf_tracer()
%
% Outputs:
%
%   result - signed proton/carbon precession and diffusion comparisons

function result=test_ddf_tracer()

% Build independently moving proton and carbon spin-half substances
result=new_test_result('kernel/ddf_tracer','Two-isotope DDF',...
                       'Check source concentration, signed target phase, and species diffusion.');
sys.magnet=1;
sys.isotopes={'1H','13C'};
inter.chem.parts={1,2};
inter.chem.concs=[1 1];
bas.formalism='sphten-liouv';
bas.approximation={'none','none'};
inter.magnetisation=[0.05 0];
passive=test_spin_system(sys,inter,bas);
inter.magnetisation=[0.05 0.03];
s=test_spin_system(sys,inter,bas);

% Prepare both species at 45 degrees in a uniform periodic needle
parameters.npts=[10 10 10];
parameters.dims=[1 2 3]*1e-3;
parameters.deriv={'faces','reflecting'};
parameters.diff=0;
parameters.mask=true(parameters.npts);
parameters.spins=s.comp.isotopes;
parameters.offset=[0 0];
parameters.needs={'ddf'};
parameters.frames=[1 2];
nvox=prod(parameters.npts);
parameters.rlx_ph={};
parameters.rlx_op={};
parameters.rho0_st=cell(1,2);
parameters.rho0_ph={ones(parameters.npts),ones(parameters.npts)};
parameters.rho_ref=coil_state(s,'Lz','all');
ref=zeros(1,2);
for q=1:2
    z=coil_state(s,'Lz',q);
    ref(q)=real(z'*z);
    parameters.rho0_st{q}=z+coil_state(s,'Lx',q);
end
parameters.field='periodic';
parameters.demag_factor=0;
parameters.coil_ph={ones(parameters.npts)/nvox};
parameters.duration=[0;0.01];
parameters.steps=[1;16];
parameters.gradient=zeros(2,3);
parameters.rf=zeros(2,2);
parameters.acquire=true(2,1);

% Test passive and reciprocal limits with independent fixed receivers
mu0=1.25663706127e-6;
for sample={passive,s}

    % Read the source strengths for this preparation
    density=sample{1}.inter.magnetisation;
    carbon=density(2);
    for q=1:2

        % Compare each isotope with its predicted precession
        parameters.coil_st={coil_state(s,'L+',q)};
        fid=imaging(sample{1},@ddf_sequence,parameters);
        rate=s.inter.gammas(q)*mu0*(sum(density)+density(q)/2)/3;
        result=test_close(result,sprintf('group %d, carbon %g A/m',q,carbon),...
                          fid(2)/fid(1),exp(1i*rate*parameters.duration(2)),2e-7,0,...
                          'only the matching frame supplies transverse feedback');

    end

end

% Decay the first reflecting-slab eigenmode at two independent rates
parameters.needs={};
diffusivity=[2e-9 7e-10];
spacing=parameters.dims./parameters.npts;
profile=repmat(cos(pi*((1:parameters.npts(1))'-0.5)/parameters.npts(1)),[1 parameters.npts(2:3)]);
parameters.rho0_ph={profile,profile};
parameters.coil_ph={profile};
parameters.duration(2)=1;
parameters.diff=diffusivity;
for q=1:2

    % Check the lattice decay rate for this isotope
    parameters.coil_st={coil_state(s,'L+',q)};
    fid=imaging(s,@ddf_sequence,parameters);
    rate=diffusivity(q)*(2*sin(pi/(2*parameters.npts(1)))/spacing(1))^2;
    result=test_close(result,sprintf('diffusion of group %d',q),...
                      fid(2)/fid(1),exp(-rate*parameters.duration(2)),2e-8,0,...
                      'each molecular block follows its own no-flux Laplacian');

end

% Detect carbon at rest in the field of a diffusing longitudinal proton mode
parameters.diff=[diffusivity(1) 0];
parameters.needs={'ddf'};
parameters.rho0_st={coil_state(s,'Lz',1),coil_state(s,'Lx',2)};
parameters.rho0_ph={profile,ones(parameters.npts)};
parameters.coil_st={coil_state(s,'L+',2)};
parameters.coil_ph={zeros(parameters.npts)};
parameters.coil_ph{1}(1,1,1)=1;
parameters.duration(2)=0.2;
fid=imaging(passive,@ddf_sequence,parameters);
decay=diffusivity(1)*(2*sin(pi/(2*parameters.npts(1)))/spacing(1))^2;
phase=spin('13C')*mu0*(0.05/3)*profile(1)*(-expm1(-decay*parameters.duration(2)))/decay;
result=test_close(result,'tracer in a decaying proton grating',fid(2)/fid(1),...
                  exp(1i*phase),2e-7,0,'reporter phase integrates the evolving source field');

% Rotate only carbon, then encode its phase along all three axes
parameters.diff=0;
parameters.needs={};
parameters.rho0_st={coil_state(s,'Lz',1),coil_state(s,'Lz',2)};
parameters.rho0_ph={ones(parameters.npts),ones(parameters.npts)};
parameters.duration=[1e-3;2e-3];
parameters.rf=[0 1i*pi/(2*parameters.duration(1));0 0];
parameters.gradient(2,:)=[2 -3 5]*1e-3;
parameters.coil_st={coil_state(s,'L+',2)};
parameters.coil_ph={zeros(parameters.npts)};
voxel=[2 4 9];
parameters.coil_ph{1}(voxel(1),voxel(2),voxel(3))=1;
fid=imaging(s,@ddf_sequence,parameters);
coord=(voxel-(1+parameters.npts)/2).*spacing;
phase=spin('13C')*dot(coord,parameters.gradient(2,:))*parameters.duration(2);
result=test_close(result,'finite RF and oblique encoding',fid,...
                  ref(2)*[1;exp(1i*phase)],2e-8,0,...
                  'selective Y rotation then cell-centred carbon Zeeman phase');

% Source densities follow sites through input merging and particle removal
left=sys;
left.isotopes={'1H'};
right=sys;
right.isotopes={'13C'};
water.magnetisation=0.05;
reporter.magnetisation=-0.03;
[~,material]=merge_inp({left,right},{water,reporter});
result=test_close(result,'merged source densities',material.magnetisation,[0.05 -0.03],0,0,...
                  'signed densities are concatenated in isotope order');
reduced=kill_spin(s,1);
result=test_close(result,'retained source density',reduced.inter.magnetisation,0.03,0,0,...
                  'removing the proton retains the carbon value');

end


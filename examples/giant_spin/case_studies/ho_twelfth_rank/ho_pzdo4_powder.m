% Powder-averaged pulsed-field magnetisation of the Ho(pzdo)4 metal-
% organic framework, a J=8 giant spin with a crystal field to twelfth
% spherical rank, under a 10 T/ms linear sweep at 2 K with spin-phonon
% relaxation in the generalised Lindblad form of Saito and Miyashita.
% The magnetisation of every orientation of the two-angle Lebedev grid
% is plotted in grey alongside the powder average in red and the ther-
% mal equilibrium powder average in blue. Reproduces Fig 3 of
%
%                   https://arxiv.org/abs/2609.16352
%
% with the axis limits and curve placement of that paper; the paper
% uses a 170-point Lebedev grid, the nearest grid shipped with Spinach
% has 194 points.
%
% Calculation time: hours
%
% ilya.kuprov@weizmann.ac.il

function ho_pzdo4_powder()

% Crystal field parameters, cm^-1, ranks 2 to 12 in Stevens operator convention
[ks,qs,bkq]=ho_pzdo4_params();

% Convert Stevens coefficients to spherical tensors, Hz, rank by rank
coeff=cell(1,12); euler=cell(1,12);
for k=1:12

    % Collect the Stevens components of this rank
    stev=zeros(2*k+1,1); sel=(ks==k); 
    stev(qs(sel)+k+1)=bkq(sel);

    % Convert to the spherical basis in the crystal frame
    coeff{k}=stev2sph(k,icm2hz(stev)); 
    euler{k}=[0 0 0];

end

% Magnet must be 1 Tesla, the field is set by the sweep
sys.magnet=1.0;

% Parallel pool size
sys.parallel={'processes',16};

% J=8 giant spin, effective g-factor 1.24, phonon bath at 2 K
sys.isotopes={'E17'};
inter.zeeman.scalar={1.24};
inter.giant.coeff={coeff};
inter.giant.euler={euler};
inter.temperature=2.0;

% Formalism and basis set
bas.formalism='zeeman-hilb';
bas.approximation={'none'};

% Spinach housekeeping
spin_system=create(sys,inter);
spin_system=basis(spin_system,bas);

% Spin-phonon coupling: unit elements between adjacent rounded m_J states
Jz=full(operator(spin_system,'Lz','E17')); 
mj=round(2*diag(Jz))/2;
parameters.phonon_x=double(abs(mj-mj.')==1);

% Super-Ohmic bath in rad/s: lambda^2*I0, lambda=10 cm^-1, I0=1e-14 ps/rad
parameters.phonon_alpha=2;
parameters.phonon_i0=1e2*1e-14*1e12*(1e-12)^2*0.1883651568463003^2;

% Observable: magnetic moment along Z in Bohr magnetons
parameters.coil=-1.24*Jz;

% Sweep: 10 T/ms to 10 T in 10 ns stairs, output every 1000 stairs
parameters.field_prof=@(t)1e4*t;
parameters.timestep=1e-8; 
parameters.nsteps=1e5; 
parameters.nout=1000;

% Two-angle Lebedev grid, 194 points, separate outputs for each orientation
parameters.spins={'E17'}; 
parameters.grid='leb_2ang_rank_23';
parameters.needs={'zeeman_op'}; 
parameters.sum_up=false;

% Run the simulation
[answers,sph_grid]=powder(spin_system,@pulsed_field,parameters,'labframe');

% Powder average of the magnetisation
fields=answers{1}.field; m_avg=zeros(size(fields));
for n=1:numel(answers)
    m_avg=m_avg+sph_grid.weights(n)*answers{n}.obs;
end

% Thermal equilibrium magnetisation, powder averaged, at the same fields
[I,Q]=hamiltonian(assume(spin_system,'labframe')); 
[ZI,ZQ]=hamiltonian(assume(spin_system,'labframe','zeeman'));
m_eq=zeros(size(fields));
for n=1:numel(answers)

    % Separate the field-independent and Zeeman terms at this orientation
    angles=[sph_grid.alphas(n) sph_grid.betas(n) sph_grid.gammas(n)];
    H0=I+orientation(Q,angles); 
    Z=ZI+orientation(ZQ,angles); H0=H0-Z;

    % Accumulate the weighted equilibrium magnetisation at each field
    for k=1:numel(fields)
        H=full(H0+fields(k)*Z); 
        rho=equilibrium(spin_system,(H+H')/2);
        m_eq(k)=m_eq(k)+sph_grid.weights(n)*real(hdot(parameters.coil,rho));
    end

end

% Single orientations in grey, powder average in red, and equilibrium in blue
kfigure(); hold on;
for n=1:numel(answers)
    h_one=plot(fields,answers{n}.obs,'Color',[0.8 0.8 0.8]);
end
h_avg=plot(fields,m_avg,'r-','LineWidth',1.5);
h_eq=plot(fields,m_eq,'b-','LineWidth',1.5); hold off;
kgrid; xlim([0 10]); xticks(0:2.5:10); ylim([0 8]);
kxlabel('$B$ (T)'); kylabel('Magnetisation ($\mu_B$)');
klegend([h_one h_avg h_eq],{'QME per orientation',...
        'QME powder average','Equil powder average'},...
        'Location','southeast');

end


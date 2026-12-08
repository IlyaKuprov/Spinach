% Test: kernel/tedor | Finite-pulse TEDOR
% Tests finite-pulse TEDOR with independent Hilbert-space matrix
% products. Syntax:
%
%                       result=test_tedor()
%
% Outputs:
%
%    result  - regression result structure for the complex FID,
%              selection, and null checks
%
% talos@spindynamics.org

function result=test_tedor()

% Register the independent event and pathway checks
result=new_test_result('kernel/tedor','Finite-pulse TEDOR',...
                       'Direct and ZF schedules must retain signed complex signals.');

% Define the heteronuclear spin pair
sys.magnet=9.4;
sys.isotopes={'15N','13C'};

% Scalar coupling for the known secular drift
inter.coupling.scalar={[] 1350; [] []};

% Basis set
bas.formalism='sphten-liouv';
bas.approximation={'none'};

% Spinach housekeeping
spin_system=test_spin_system(sys,inter,bas);

% TEDOR channels and spinning conditions
parameters.spins=sys.isotopes;
parameters.rate=8000;
parameters.axis=[sqrt(2/3) 0 sqrt(1/3)];

% Serial single-crystal calculation
parameters.max_rank=0;
parameters.grid='single_crystal';
parameters.serial=true;

% Finite-pulse acquisition with detunings and repeated, unsorted mixing counts
parameters.offset=[355 -215];
parameters.ncycles=[1 0 3 1];
parameters.npoints=4;
parameters.rf=25e3;

% Assemble the four-level reference spin operators independently of Spinach
Ix=kron([0 1; 1 0]/2,eye(2));
Iz=kron(diag([1 -1])/2,eye(2));
Sx=kron(eye(2),[0 1; 1 0]/2);
Sy=kron(eye(2),[0 -1i; 1i 0]/2);
Sz=kron(eye(2),diag([1 -1])/2);

% Secular drift of the detuned pair
H=2*pi*(1350*Iz*Sz+355*Iz-215*Sz);

% RF strength and nominal pi pulse width
drive=2*pi*parameters.rf;
width=0.5/parameters.rf;

% Rotor timing and free evolution under the drift
period=1/parameters.rate;
delay=@(t) expm(-1i*H*t);
gap=period/2-width;

% Finite pi pulses including drift
rot_ix=expm(-1i*(H+drive*Ix)*width);
rot_sx=expm(-1i*(H+drive*Sx)*width);
rot_sy=expm(-1i*(H+drive*Sy)*width);

% Ideal quarter turns on the two channels
rot_i=expm(-1i*pi*Ix/2);
rot_s=expm(-1i*pi*Sx/2);

% Propagators for direct mixing and rotor-period acquisition
mix=delay(gap/2)*rot_sx*delay(gap)*rot_sx*delay(gap/2);
receive=delay(gap/2)*rot_ix*delay(gap)*rot_ix*delay(gap/2);

% Finite conversion pulse on both channels
convert=expm(-1i*(H+drive*(Ix+Sx))*width/2);

% Complex receiver on the second channel
receiver=Sx+1i*Sy;

% Allocate the direct transfer reference
ref=zeros(parameters.npoints,numel(parameters.ncycles));

% Read sample k after k-1 acquisition blocks at each mixing count
for n=1:numel(parameters.ncycles)
    for k=1:parameters.npoints
        U=receive^(k-1)*convert*mix^parameters.ncycles(n);
        ref(k,n)=trace(receiver'*U*Ix*U')/4;
    end
end

% Prepare direct transfer from nitrogen to the carbon receiver
parameters.sequence='direct';
parameters.rho0=state(spin_system,'Lx','15N');
parameters.coil=coil_state(spin_system,'L+','13C');

% Acquire the production FID
signal=singlerot(spin_system,@tedor,parameters,'nmr');

% Test chronological ordering and column mapping
result=test_close(result,'direct complex FID',signal,ref,1e-10,0,...
                  'Finite conversion and readout preserve unsorted, repeated mixing counts.');

% Acquire the immediate point when no acquisition interval is requested
parameters.npoints=1;
single_point=singlerot(spin_system,@tedor,parameters,'nmr');

% Compare the single point with the first reference sample
result=test_close(result,'immediate single point',...
                  single_point,ref(1,:),1e-10,0,...
                  'The first and only point precedes the receiver-period train.');

% Construct the two ZF recoupling arms on the same complete basis
first=rot_sy*delay(gap)*rot_sx*delay(gap);
second=delay(gap)*rot_sy*delay(gap)*rot_sx;

% Central echo between the arms
echo=delay(period-width/2)*rot_ix*delay(period-width/2);

% Keep single-quantum matrix elements on I that are diagonal on S
mask=zeros(4);
mask([3 8 9 14])=1;

% Allocate the echo references and the rejected-coherence norms
ref=zeros(2,numel(parameters.ncycles));
rejected=zeros(size(parameters.ncycles));

% Evaluate both ZF paths at each mixing count
for n=1:numel(parameters.ncycles)

    % Evolve the initial transverse spin order through the recoupling sandwich
    count=parameters.ncycles(n);
    U=second^count*echo*first^count;
    prepared=U*Ix*U';

    % Individual quarter turns in place of the collapsed production rotations
    minus=rot_i*rot_s'*rot_i*rot_s;
    plus=rot_i*rot_s*rot_i*rot_s;

    % Apply the two phase branches to the prepared state
    rho_minus=minus*prepared*minus';
    rho_plus=plus*prepared*plus';

    % Element filter on the opposite-phase branch
    filtered=mask.*rho_minus;

    % Normalised traces for the signed cycle and element filter after recoupling
    ref(:,n)=[trace(Ix*U*(rho_plus-rho_minus)*U');...
              trace(Ix*U*filtered*U')]/4;

    % Measure the coherence rejected by the element filter
    rejected(n)=norm(rho_minus-filtered,'fro');

end

% ZF detection requires no direct-acquisition length
parameters=rmfield(parameters,'npoints');
parameters.coil=coil_state(spin_system,'Lx','15N');

% Acquire the signed-cycle echo
parameters.sequence='zf-cycle';
cycled=singlerot(spin_system,@tedor,parameters,'nmr');

% Acquire the element-filter echo
parameters.sequence='zf-filter';
filtered=singlerot(spin_system,@tedor,parameters,'nmr');

% Compare both echoes with their independent Hilbert-space references
result=test_close(result,'signed cycle and element filter',...
                  [cycled; filtered],ref,1e-10,0,...
                  'Signed receiver cycling and element selection use different operations.');

% Check that the fixture populates rejected matrix elements
result=test_true(result,'nontrivial rejected elements',max(rejected)>1e-3,...
                 'The finite-pulse fixture populates coherence outside the mask.');

% Replace scalar coupling with a tilted dipole
inter.coupling.scalar=cell(2);
inter.coupling.eigs={[] [1000 1000 -2000]; [] []};
inter.coupling.euler={[] [0.23 0.68 0]; [] []};

% Build the dipolar spin system
spin_system=test_spin_system(sys,inter,bas);

% Direct acquisition with rotor harmonics and carbon detection
parameters.max_rank=8;
parameters.npoints=4;
parameters.sequence='direct';
parameters.coil=coil_state(spin_system,'L+','13C');

% Simulate the tilted dipole in a single crystallite
dipolar=singlerot(spin_system,@tedor,parameters,'nmr');

% Check for a detectable carbon FID with one-cycle mixing
result=test_true(result,'resolved direct transfer',norm(dipolar(:,1))>1e-3,...
                 'Rotor-synchronised inversion recouples a tilted dipole.');

% Turn off the dipole without removing RF or detuning
inter.coupling.eigs{1,2}=[];
inter.coupling.euler{1,2}=[];

% Rebuild the uncoupled spin system
spin_system=test_spin_system(sys,inter,bas);

% Direct acquisition with the same carbon receiver
parameters.sequence='direct';
parameters.coil=coil_state(spin_system,'L+','13C');
uncoupled=singlerot(spin_system,@tedor,parameters,'nmr');

% Check for null transfer between the independent spins
result=test_close(result,'uncoupled direct transfer',...
                  uncoupled,zeros(size(dipolar)),1e-10,0,...
                  'Independent spins cannot transfer magnetisation.');

end



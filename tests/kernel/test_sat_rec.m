% Test: kernel/sat_rec | Zeeman saturation recovery
% Compares IME recovery of two equally populated protons with explicit
% propagation from trace-normalised identities. An uncoupled carbon
% doubles the second Hilbert dimension without changing proton intensity.
% Syntax:
%
%                    result=test_sat_rec()
%
% Outputs:
%
%     result - FID comparison at zero and nonzero recovery delays

function result=test_sat_rec()

% Specify two resolved protons with identical polarisation
result=new_test_result('kernel/sat_rec','Zeeman saturation recovery',...
                       'A spectator must not amplify the proton signal.');
sys.magnet=14.1; sys.isotopes={'1H','1H','13C'};
inter.chem.parts={1,2:3}; inter.chem.concs=[0.5 0.5];
inter.relaxation={'damp'}; inter.damp_rate=1; inter.rlx_keep='secular';
inter.zeeman.scalar={-1,1,0}; inter.equilibrium='IME'; inter.temperature=298;
bas.formalism='zeeman-liouv'; bas.approximation={'none','none'};
spin_system=assume(test_spin_system(sys,inter,bas),'nmr');
H=hamiltonian(spin_system);

% Construct stretched unit-trace identities and a common proton bias
a=eye(2)/2; b=eye(4)/4; unit=[a(:);b(:)];
target=unit+0.01*operator(spin_system,'Lz','1H','left')*unit;

% Relax all traceless modes at one inverse second
R=blkdiag(2*a(:)*a(:)',4*b(:)*b(:)')-eye(20);
R=thermalize(spin_system,R,[],[],target,'IME');

% Acquire the saturation-recovery experiment
parameters.spins={'1H'}; parameters.sweep=4000; parameters.npoints=8;
parameters.max_delay=1; parameters.n_delays=2;
fids=sat_rec(spin_system,parameters,H,R,sparse(20,20));

% Propagate each concentration-weighted block independently
pulse=expm(full(-1i*pi*operator(spin_system,'Ly','1H')/2));
coil=coil_state(spin_system,'L+','1H');
G=full(R-1i*H); dwell=expm(G/parameters.sweep);
reference=zeros(size(fids));
for n=0:parameters.n_delays
    rho=pulse*expm(G*n*parameters.max_delay/parameters.n_delays)*unit/2;
    for k=1:parameters.npoints
        reference(k,n+1)=coil'*rho;
        rho=dwell*rho;
    end
end

% Allow for numerical propagation error in the complex FIDs
result=test_close(result,'Recovery FIDs',fids,reference,1e-10,0,...
                  'Each saturated block must have trace one half.');

end


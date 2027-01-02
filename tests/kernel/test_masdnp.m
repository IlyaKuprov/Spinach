% Test: kernel/masdnp | Rotor phase of MAS DNP readout
% Compare integer and fractional turns with direct matrix
% exponentials for a tilted g tensor.
% Syntax:
%
%                    result=test_masdnp()
%
% Outputs:
%
%    result - regression test result with explanatory messages
%
% talos@spindynamics.org

function result=test_masdnp()

% Declare the test
result=new_test_result('kernel/masdnp','Rotor phase of MAS DNP readout',...
                       'Readout begins at the end of microwave preparation.');

% Tilted anisotropic electron at X band
sys.magnet=0.35;
sys.isotopes={'E'};
bas.formalism='sphten-liouv';
bas.approximation={'none'};
inter.temperature=100;
inter.zeeman.euler{1}=[0.4 0.7 0.2];
inter.zeeman.eigs{1}=[2.002315 2.002320 2.002322];
spin_system=test_spin_system(sys,inter,bas);

% Prepare a full rotor cycle
par.spins={'E'};
par.rate=50e3;
par.axis=[sqrt(2/3) 0 sqrt(1/3)];
par.max_rank=1;
par.mw_pwr=2*pi*17e3;
par.mw_frq=sys.magnet*spin('E')/(2*pi)+8e3;
par.mw_time=1/par.rate;
par.grid='single_crystal';
par.coil=coil_state(spin_system,'Lz','E');
actual=masdnp(spin_system,par);

% Build exact propagators
grid_data=load([par.grid '.mat']);
par.orientation=[grid_data.alphas grid_data.betas grid_data.gammas];
par.masframe='rotor';
par.rframes={};
par.offset=par.mw_frq-sys.magnet*spin('E')/(2*pi);
H=rotor_stack(spin_system,par,'esr');
X=operator(spin_system,'Lx','E');
R=relaxation(spin_system);
U=cell(1,3);
V=cell(1,3);
for k=1:3
    V{k}=expm(full(-1i*(H{k}+par.mw_pwr*X+1i*R)/(6*par.rate)));
    U{k}=V{k}*V{k};
end

% Prepare with the full cycle and sample before each interval
eq=equilibrium(spin_system,hamiltonian(assume(spin_system,'labframe'),'left'));
rho=U{3}*U{2}*U{1}*eq;
detection=grid_data.weights*par.coil'/(3*(par.coil'*eq));
ref=detection*(rho+U{1}*rho+U{2}*U{1}*rho);

% Check the normalised rotor average
result=test_close(result,'rotor average',actual,ref,1e-10,0,...
                  'The first interval advances the prepared state to sample two.');

% At one and a half turns the samples fall halfway through intervals 2, 3, and 1
par.mw_time=1.5/par.rate;
actual=masdnp(spin_system,par);
rho=U{1}*rho;
ref=detection*(V{2}*rho+V{3}*U{2}*rho+V{1}*U{3}*U{2}*rho);
result=test_close(result,'fractional turn',actual,ref,1e-10,0,...
                  'Preparation and readout must share the same rotor phase.');

end


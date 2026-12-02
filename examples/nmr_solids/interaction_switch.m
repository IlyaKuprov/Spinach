% Switch a heteronuclear scalar interaction off and back on.
% The proton coherence accumulates conditional phase only while J is on.
%
% talos@spindynamics.org

function interaction_switch()

% Specify a proton and a carbon with an 80 Hz scalar coupling
sys.magnet=9.4;
sys.isotopes={'1H','13C'};
sys.parallel={'processes',1};
sys.output='hush';
inter.zeeman.scalar={0,0};
inter.coupling.scalar=cell(2);
j_hz=80;
inter.coupling.scalar{1,2}=j_hz;

% Basis set
bas.formalism='zeeman-hilb';
bas.approximation={'none'};

% Precompute the coupled and decoupled rotating-frame Hamiltonians
spin_system=basis(create(sys,inter),bas);
H_on=hamiltonian(assume(spin_system,'nmr'));
inter.coupling.scalar{1,2}=0;
off_system=basis(create(sys,inter),bas);
H_off=hamiltonian(assume(off_system,'nmr'));

% Proton coherence and receiver
rho=state(spin_system,'L+','1H');
coil=coil_state(spin_system,'L+','1H');

% Switch schedule and acquisition timing
j_on=[true false true];
nsteps=[20 30 20];
dt=1e-4;
edges=[0 cumsum(nsteps)];
generators={H_off,H_on};
signal=complex(zeros(edges(end)+1,1));

% Acquire in each interval using the state left by the previous interval
for n=1:numel(nsteps)

    % Detect from the starting boundary through the ending boundary
    H=generators{1+j_on(n)};
    signal(edges(n)+1:edges(n+1)+1)=...
        evolution(spin_system,H,coil,rho,dt,nsteps(n),'observable');

    % Carry the final density matrix into the next interval
    if n<numel(nsteps)
        rho=step(spin_system,H,rho,dt*nsteps(n));
    end

end

% Compare to the analytic phase accumulated during J-on time only
on_time=dt*[0 cumsum(repelem(j_on,nsteps))];
expected=cos(pi*j_hz*on_time).';
signal=signal/signal(1);
assert(max(abs(signal-expected))<1e-10);

% Plot both the held coherence and its resumed scalar evolution
kfigure();
times=(0:edges(end))*dt;
plot(times,real(signal),times,expected,'--');
kxlabel('time, seconds');
kylabel('normalised proton coherence');
klegend({'Switched generators','Analytic evolution'});

end



% Three dipolar coupled protons under magic angle spinning: evolution
% within and across rotor periods from the Floquet-Magnus expansion in
% the average Hamiltonian (AHT) and Van Vleck (FVV) gauges, compared to
% direct time-ordered propagation. Both gauges include their endpoint
% kicks, so that the evolution inside the rotor period is compared on
% the same footing. Related to Sections 4.2-4.3, Eq. (39), and Figs. 9-11
% of Bock, Ernst, and Uhrig,
%
%                https://doi.org/10.5194/mr-2026-10
%
% with one crystallite and illustrative proton coordinates rather than
% the parameters and the powder averaged spectra of the paper. Order 2
% here is the third order in the paper.
%
% Calculation time: seconds.
%
% talos@spindynamics.org

function fme_mas_three_spin()

% Magnet field
sys.magnet=9.4;

% Isotopes
sys.isotopes={'1H','1H','1H'};

% Chemical shifts, ppm
inter.zeeman.scalar={0,2,5};

% Coordinates, Angstrom
inter.coordinates={[0 0 0],[0 0 2.5],[2.2 0.6 1.0]};

% Basis set
bas.formalism='zeeman-hilb';
bas.approximation={'none'};

% Spinach housekeeping
spin_system=create(sys,inter);
spin_system=basis(spin_system,bas);

% Rotor stack parameters
parameters.axis=[sqrt(2/3) 0 1/sqrt(3)];
parameters.offset=0;
parameters.spins={'1H'};
parameters.max_rank=2;
parameters.rframes={};
parameters.orientation=[0.3 0.7 0.2];
parameters.masframe='magnet';

% Hamiltonian at five points of the rotor period
stack=rotor_stack(spin_system,parameters,'nmr');
stack=cellfun(@full,stack,'UniformOutput',false);

% Five Fourier components of a rank two interaction
fourier_h=fftshift(fft(cat(3,stack{:}),[],3),3)/numel(stack);
H=cell(1,5);
for n=1:5
    H{n}=fourier_h(:,:,n);
end

% Spinning rate, Hz
rate=25000;

% Rotor frequency in the sign convention of the rotor stack
omega=-2*pi*rate;
period=1/rate;

% Effective Hamiltonians and kick operators in both gauges
[F_aht,K_aht]=floquet_magnus(H,omega,2,0,'aht');
[F_fvv,K_fvv]=floquet_magnus(H,omega,2,0,'van_vleck');

% Initial and detection states
rho0=state(spin_system,'Lx','all');
coil=coil_state(spin_system,'Lx','all');
normalisation=hdot(coil,rho0);

% Time grid, twenty rotor periods
times=linspace(0,20*period,801);
timestep=times(2)-times(1);
nsteps=numel(times)-1;

% Time-dependent Hamiltonian from its Fourier series
input_harmonics=-2:2;
ham_at=@(t)sum(fourier_h.*reshape(exp(1i*input_harmonics*omega*t),1,1,[]),3);

% Direct reference at two substep counts
reference=zeros(numel(times),2);
for m=1:2

    % Substep duration and starting state
    substeps=8*2^(m-1);
    dt=timestep/substeps;
    rho=rho0;

    % Time-ordered propagation with three-point quadrature
    for n=1:numel(times)
        reference(n,m)=real(hdot(coil,rho))/normalisation;
        if n==numel(times), break; end
        for k=1:substeps
            t=times(n)+(k-1)*dt;
            generators={ham_at(t),ham_at(t+dt/2),ham_at(t+dt)};
            rho=step(spin_system,generators,rho,dt);
        end
    end

end

% Make sure the reference is converged
ref_error=max(abs(reference(:,1)-reference(:,2)));
assert(ref_error<1e-8,'the direct reference needs a finer time grid.');
disp(['Reference refinement difference: ' num2str(ref_error,3)]);

% Kick operators as arrays over their harmonics
K_aht=cellfun(@full,K_aht,'UniformOutput',false);
K_fvv=cellfun(@full,K_fvv,'UniformOutput',false);
kicks_aht=cat(3,K_aht{:});
kicks_fvv=cat(3,K_fvv{:});
harmonics=-(numel(K_fvv)-1)/2:(numel(K_fvv)-1)/2;

% Initial kicks
initial_aht=step(spin_system,sum(kicks_aht,3),rho0,-1);
initial_fvv=step(spin_system,sum(kicks_fvv,3),rho0,-1);

% Evolution under the effective Hamiltonians
traj_aht=evolution(spin_system,F_aht,[],initial_aht,...
                   timestep,nsteps,'trajectory');
traj_fvv=evolution(spin_system,F_fvv,[],initial_fvv,...
                   timestep,nsteps,'trajectory');

% Signals: direct, AHT, and FVV
signal=zeros(numel(times),3);
signal(:,1)=reference(:,2);
for n=1:numel(times)

    % Kick operators at the current time
    phase=reshape(exp(1i*harmonics*omega*times(n)),1,1,[]);
    kick_aht=sum(kicks_aht.*phase,3);
    kick_fvv=sum(kicks_fvv.*phase,3);

    % Endpoint kicks
    rho_aht=step(spin_system,kick_aht,traj_aht{n},1);
    rho_fvv=step(spin_system,kick_fvv,traj_fvv{n},1);

    % Detection
    signal(n,2)=real(hdot(coil,rho_aht))/normalisation;
    signal(n,3)=real(hdot(coil,rho_fvv))/normalisation;

end

% Largest deviations from the reference
err_aht=max(abs(signal(:,2)-signal(:,1)));
err_fvv=max(abs(signal(:,3)-signal(:,1)));
disp(['Maximum signal error, AHT: ' num2str(err_aht,3)]);
disp(['Maximum signal error, FVV: ' num2str(err_fvv,3)]);

% Signals inside and across rotor periods
kfigure(); subplot(2,1,1);
plot(times/period,signal); kgrid;
kxlabel('Rotor periods'); kylabel('Normalised signal');
klegend('Direct','Full AHT','Full FVV','Location','northeast');

% Signal errors, with the stroboscopic points marked
subplot(2,1,2);
plot(times/period,signal(:,2:3)-signal(:,1)); hold on;
plot(times(1:40:end)/period,signal(1:40:end,2:3)-signal(1:40:end,1),'o');
kgrid; kxlabel('Rotor periods'); kylabel('Signal error');
klegend('AHT','FVV','AHT at $nT$','FVV at $nT$','Location','northeast');

end



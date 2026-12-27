% Test: kernel/spen_chirp | SPENDOSY chirp slice timing
% Compare the two encoding pulses with dense slice exponentials
% for a single proton at the gradient origin on resonance. Syntax:
%
%                    result=test_spen_chirp()
%
% Outputs:
%
%     result - uniform and adaptive first-point signal checks
%
% Free evolution is the identity here. Only the coherence filters,
% hard pulses, and two time-ordered chirp products affect the signal.

function result=test_spen_chirp()

% Identify the timing contract
result=new_test_result('kernel/spen_chirp','SPENDOSY chirp slice timing',...
                       'Both chirps must use the generated slice widths.');

% Place one proton at the gradient origin
sys.isotopes={'1H'};
sys.magnet=14.1;
inter.zeeman.scalar={0};
bas.formalism='sphten-liouv';
bas.approximation={'none'};
s=test_spin_system(sys,inter,bas);
p.spins=sys.isotopes;
p.dims=0.015;
p.npts=1;
p.rho0=state(s,'Lz','1H');
p.coil=coil_state(s,'L+','1H');
Z=sparse(4,4);

% Specify the encoding and readout
p.pulsenpoints=4;
p.Te=0.001;
p.BW=1000;
p.smfactor=2;
p.Ge=0.02;
p.Ga=0.05;
p.Tau=0.0016;
p.td=0.1;
p.deltat=1.5e-6;
p.npoints=3;
p.nloops=2;

% Form the hard pulse propagator
Lp=full(operator(s,'L+','1H'));
Lx=(Lp+Lp')/2;
Ly=(Lp-Lp')/2i;
P=expm(-1i*pi*Lx/2);

% Compare both timing modes
for type={'wurst','wurst-adaptive'}

    % Propagate the sequence
    p.chirptype=type{1};
    fid=spendosy(s,p,Z,Z,Z,{Z,Z,Z},Z);

    % Accumulate the ordered RF rotations
    [cx,cy,durs]=chirp_pulse(p.pulsenpoints,p.Te,p.BW,p.smfactor,p.chirptype);
    U=eye(4);
    for n=1:p.pulsenpoints
        U=expm(-1i*durs(n)*(cx(n)*Lx+cy(n)*Ly))*U;
    end

    % Follow the selected coherence pathway
    rho=coherence(s,P*p.rho0,{{'1H',+1}});
    rho=coherence(s,U*rho,{{'1H',-1}});
    rho=coherence(s,P*rho,{{'1H',0}});
    rho=coherence(s,P*rho,{{'1H',-1}});
    rho=coherence(s,U*rho,{{'1H',+1}});

    % Allow for accumulated propagation round-off
    result=test_close(result,p.chirptype,fid(1,1),p.coil'*rho,1e-10,1e-10,...
                      'The first signal must match the ordered slice product.');

end

end


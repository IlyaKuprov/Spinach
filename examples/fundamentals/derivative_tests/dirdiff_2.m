% Test of matrix exponential differentiation of second order
% Magnus product quadrature (trapdiff.m) with the result com-
% pared to the central finite difference derivative. General
% coherent + non-symmetric dissipative case is tested.
%
% u.rasulov@soton.ac.uk
% ilya.kuprov@weizmann.ac.il

function dirdiff_2()

% Formalisms to test
formalisms={'sphten-liouv','zeeman-liouv','zeeman-hilb'};

% Only test system construction depends on the formalism; the matrices are random
for n=1:numel(formalisms)

    % Get the Spinach object
    spin_system=dirdiff_test_system(formalisms{n});

    % Left and right drift generators, dissipative
    Hd={randn(50)+1i*randn(50), randn(50)+1i*randn(50)};

    % Control operator
    Hc=randn(50)+1i*randn(50);

    % A reasonable time step estimate
    dt=mean([1/norm(Hd{1},2), 1/norm(Hd{2},2)]);

    % Reasonable controls
    cL=0.1*randn()*norm(Hd{1},2);
    cR=0.1*randn()*norm(Hd{2},2);

    % Get analytical derivatives
    [DL_anl,DR_anl]=trapdiff(spin_system,Hd,Hc,dt,cL,cR);

    % Perturb each endpoint in the full interval propagator
    HL=Hd{1}+cL*Hc;
    HR=Hd{2}+cR*Hc;
    P=@(L,R)expm(-1i*dt*((L+R)/2+1i*dt*(sqrt(3)/12)*(L*R-R*L)));
    dc=eps('double')^(1/3);
    DL_num=(P(HL+dc*Hc,HR)-P(HL-dc*Hc,HR))/(2*dc);
    DR_num=(P(HL,HR+dc*Hc)-P(HL,HR-dc*Hc))/(2*dc);

    % Test analytical against finite difference
    if (norm(DL_anl-DL_num,2)<10*sqrt(eps('double')))&&...
       (norm(DR_anl-DR_num,2)<10*sqrt(eps('double')))
        disp('trapezium quadrature derivative test passed');
    else
        error('trapezium quadrature derivative test failed');
    end

end

end


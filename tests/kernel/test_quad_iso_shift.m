% Test: kernel/quad_iso_shift | Quadrupolar powder shifts
% Checks second-order powder shifts with exact oriented energies. Syntax:
%
%                 result=test_quad_iso_shift()
%
% Outputs:
%
%     result - regression test result with explanatory messages
%
% talos@spindynamics.org

function result=test_quad_iso_shift()

% Initialise the test result
result=new_test_result('kernel/quad_iso_shift','Quadrupolar powder shifts',...
                       'central and satellite corrections approach exact high-field energies.');

% Non-axial quadrupolar interaction
cq_hz=2e6;
eta=0.64;

% Signed Zeeman coefficients in Hz
fields=[80e6 320e6];

% Spin-3/2 Zeeman basis and Cartesian operators
m=[1.5 0.5 -0.5 -1.5];
lz=diag(m);
lp=diag([sqrt(3) 2 sqrt(3)],1);
operators={(lp+lp')/2,(lp-lp')/(2i),lz};

% Central and satellite transition indices
pairs=[2 3; 1 2];

% Allow exact integration of fourth-degree polynomials in cos(beta)
nodes=[ -0.861136311594053 -0.339981043584856 0.339981043584856 0.861136311594053];
weights=[0.347854845137454  0.652145154862546 0.652145154862546 0.347854845137454]/2;

% Storage for the relative errors
errors=zeros(2,2);

% Test both fields by powder quadrature of shifts from exact diagonalisation
for n=1:numel(fields)

    % Set the signed Zeeman coefficient for this field
    nu_hz=fields(n);

    % Initialise the four powder-averaged level shifts
    shifts=zeros(1,4);

    % Sample eight equally spaced alpha angles
    for alpha=(0:7)*pi/4

        % Integrate over cos(beta) at the quadrature nodes
        for k=1:numel(nodes)

            % Sample eight equally spaced gamma angles
            for gamma=(0:7)*pi/4

                % Form the oriented quadrupolar tensor
                Q=eeqq2nqi(cq_hz,eta,3/2,[alpha acos(nodes(k)) gamma]);

                % Contract the tensor with pairs of spin operators
                H=zeros(4);
                for a=1:3
                    for b=1:3
                        H=H+Q(a,b)*operators{a}*operators{b};
                    end
                end

                % Track full Hamiltonian levels by descending Zeeman ordering
                energies=sort(eig(nu_hz*lz+(H+H')/2),'descend');

                % Average level shifts with uniform alpha and gamma weights
                shifts=shifts+weights(k)*(energies.'-nu_hz*m)/64;

            end

        end

    end

    % Compare both transition shifts with differences of mean energy shifts
    for k=1:2

        % Second-order shift for this transition
        levels=pairs(k,:);
        observed=quad_iso_shift(3/2,cq_hz,eta,nu_hz,m(levels(1)),m(levels(2)));

        % Difference from quadrature relative to the perturbative shift
        expected=diff(shifts(levels));
        errors(n,k)=abs((observed-expected)/observed);

        % Require matching signs and less than 0.5% relative error
        result=test_true(result,...
                         ['signed transition ' int2str(k) ' field ' int2str(n)],...
                         sign(observed)==sign(expected)&&errors(n,k)<0.005,...
                         'full-Hamiltonian powder shifts agree in Hz and sign with perturbation theory');

    end

end

% Check that both relative errors decrease at the higher field
result=test_true(result,'high-field convergence',...
                 all(errors(2,:)<errors(1,:)),...
                 'the relative error decreases at higher field for both transitions');

% Check signed frequency reversal
plus=quad_iso_shift(3/2,cq_hz,eta,fields(1),0.5,-0.5);
minus=quad_iso_shift(3/2,cq_hz,eta,-fields(1),0.5,-0.5);
result=test_close(result,'signed field reversal',minus,-plus,0,0,...
                  'the second-order correction reverses with the signed Zeeman coefficient');

% Check zero coupling
result=test_close(result,'zero coupling',...
                  quad_iso_shift(3/2,0,eta,fields(1),0.5,-0.5),0,0,0,...
                  'without quadrupolar interactions the shift vanishes');

end



% Test: kernel/quad_iso_shift | Quadrupolar powder shifts
% Compares analytic shifts with the second-order matrix-element sum on a
% powder grid exact through rank four. Full diagonalisation checks the
% signs and the convergence of both shifts at high field. Syntax:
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
zeeman_hz=[80e6 320e6];

% Spin-3/2 Zeeman basis and Cartesian operators
spin_ops=pauli(4);
operators={spin_ops.x,spin_ops.y,spin_ops.z};
m=full(diag(spin_ops.z)).';

% Zeeman gaps in units of the signed frequency, excluding diagonal terms
level_gaps=m.'-m;
level_gaps(1:numel(m)+1:end)=Inf;

% Central and satellite transition indices
pairs=[2 3; 1 2];

% Uniform grid for each of the two azimuths
azimuths=(0:7)*pi/4;

% Allow exact integration of fourth-degree polynomials in cos(beta)
[nodes,weights]=gaussleg(-1,1,3);
weights=weights/(2*numel(azimuths)^2);

% Storage for the relative errors
errors=zeros(numel(zeeman_hz),size(pairs,1));

% Test both fields by powder quadrature of shifts from exact diagonalisation
for n=1:numel(zeeman_hz)

    % Set the signed Zeeman coefficient for this field
    nu_hz=zeeman_hz(n);

    % Initialise the four powder-averaged level shifts
    shifts=zeros(size(m));
    second_order=zeros(size(m));

    % Sample eight equally spaced alpha angles
    for alpha=azimuths

        % Integrate over cos(beta) at the quadrature nodes
        for k=1:numel(nodes)

            % Sample eight equally spaced gamma angles
            for gamma=azimuths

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
                H=(H+H')/2;
                energies=sort(eig(nu_hz*spin_ops.z+H),'descend');

                % Average level shifts with uniform alpha and gamma weights
                shifts=shifts+weights(k)*(energies.'-nu_hz*m);

                % Average the independent second-order level shifts
                second_order=second_order+weights(k)*...
                             sum(abs(H).^2./level_gaps,2).'/nu_hz;

            end

        end

    end

    % Roundoff in two level sums over all nodes on the second-order Hz scale
    roundoff=2*numel(nodes)*numel(azimuths)^2*eps(cq_hz^2/abs(nu_hz));

    % Compare both transition shifts with differences of mean energy shifts
    for k=1:size(pairs,1)

        % Second-order shift for this transition
        levels=pairs(k,:);
        observed=quad_iso_shift(3/2,cq_hz,eta,nu_hz,m(levels(1)),m(levels(2)));

        % Difference from quadrature relative to the perturbative shift
        expected=diff(shifts(levels));
        errors(n,k)=abs((observed-expected)/observed);

        % Compare the analytic shift with the independent second-order powder sum
        result=test_close(result,...
                          ['powder sum: transition ' int2str(k) ' field ' int2str(n)],...
                          observed,diff(second_order(levels)),roundoff,0,...
                          'the powder sum reproduces the analytic shift in Hz');

        % Require the sign found by exact diagonalisation at this field
        result=test_true(result,...
                         ['signed transition ' int2str(k) ' field ' int2str(n)],...
                         sign(observed)==sign(expected),...
                         'full-Hamiltonian and perturbative shifts have the same sign');

    end

end

% Check that both relative errors decrease at the higher field
result=test_true(result,'high-field convergence',...
                 all(errors(2,:)<errors(1,:)),...
                 'the relative error decreases at higher field for both transitions');

% Check signed frequency reversal
pos_shift=quad_iso_shift(3/2,cq_hz,eta,zeeman_hz(1),0.5,-0.5);
neg_shift=quad_iso_shift(3/2,cq_hz,eta,-zeeman_hz(1),0.5,-0.5);
result=test_close(result,'signed field reversal',neg_shift,-pos_shift,0,0,...
                  'the second-order correction reverses with the signed Zeeman coefficient');

% Check zero coupling
result=test_close(result,'zero coupling',...
                  quad_iso_shift(3/2,0,eta,zeeman_hz(1),0.5,-0.5),0,0,0,...
                  'without quadrupolar interactions the shift vanishes');

end



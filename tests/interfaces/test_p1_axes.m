% Test: interfaces/p1_axes | P1 carbon principal axes
% Check the carbon tensors with nonorthogonal tabulated axes. Syntax:
%
%                     result=test_p1_axes()
%
% Outputs:
%
%     result - principal value and axial direction checks
%
% talos@spindynamics.org

function result=test_p1_axes()

% Rounded directions must not distort the hyperfine spectrum
result=new_test_result('interfaces/p1_axes','P1 carbon principal axes',...
                       'the tabulated principal values must survive rotation.');

% Sorted G4, G5, and G10 principal values in Hz
sites=[4 5 10];
values=1e6*[8.122 8.579 11.757;
            1.000 1.100  2.800;
            2.700 2.700  4.800];

% Rotate the unique G10 axis from cubic to laboratory coordinates
for v={'100','110','111'}

    % The third axis has polar angle 19 degrees and azimuth 45 degrees
    parameters.orientation=v{1};
    R=rotmat_align(v{1}-'0',[0 0 1]);
    u=R*[sind(19)/sqrt(2); sind(19)/sqrt(2); cosd(19)];
    for q={'14N','15N'}

        % Obtain the public model for each nitrogen isotope
        parameters.nitrogen=q{1};
        [sys,inter]=diamond_p1_13c(parameters);
        label=[v{1} ' ' q{1} ' '];
        for n=1:numel(sites)

            % Allow roundoff from the rotations and eigensolver
            k=sites(n)+2;
            A=inter.coupling.matrix{1,k};
            result=test_close(result,[label sys.labels{k}],sort(eig(A)),values(n,:)',0,100*eps,...
                              'the principal values must match the source table.');

        end

        % Check the eigenvector independently of the degenerate transverse plane
        result=test_close(result,[label 'G10 axis'],inter.coupling.matrix{1,12}*u,4.8e6*u,0,100*eps,...
                          'the unique G10 axis must retain its tabulated direction.');

    end

end

end


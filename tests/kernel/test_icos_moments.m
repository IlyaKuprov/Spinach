% Test: kernel/icos_moments | Icosahedral powder moments
% Checks all eight two-angle icosahedral grids. Syntax:
%
%                  result=test_icos_moments()
%
% Outputs:
%
%     result - checks of normalisation and axial moments
%
% Uniform spherical averaging makes x=cos(beta) uniform on [-1,1].
% Integrating the polynomials gives zero for P6 and 2/35 for P2^3.
% The unsubdivided icosahedron has equal cell areas but does not
% integrate rank six exactly. After the first subdivision, errors
% decrease approximately fourfold per refinement.
%
% talos@spindynamics.org

function result=test_icos_moments()

% Bound absolute P6 and relative third-moment errors at each resolution
counts=[12 42 162 642 2562 10242 40962 163842];
p6_tol=[0.14 4.3e-3 1.1e-3 2.6e-4 6.4e-5 1.6e-5 4e-6 1e-6];
cube_tol=[0.57 1.8e-2 4.2e-3 1.1e-3 2.7e-4 7e-5 2e-5 5e-6];

% Check the stored quadratures against spherical averages
result=new_test_result('kernel/icos_moments','Icosahedral powder moments',...
                       'the grids must integrate axial moments with decreasing error');
for n=1:numel(counts)

    % Read the shipped nodes and weights
    name=sprintf('icos_2ang_%dpts.mat',counts(n));
    grid=load(fullfile(fileparts(which('grid_trian')),name),'alphas','betas','gammas','weights');

    % Integer concatenation would round the angles passed to orientation
    angles=[grid.alphas grid.betas grid.gammas];
    result=test_true(result,[name ' angles'],isa(angles,'double'),...
                     'the assembled Euler angles must retain double precision');

    % Check the spherical probability measure
    result=test_true(result,[name ' positive'],all(grid.weights>0),...
                     'every Voronoi cell has positive area');
    result=test_close(result,[name ' sum'],sum(grid.weights),1,1e-12,0,...
                      'normalised cell areas must sum to one');

    % The twelve original vertices are equivalent by symmetry
    if counts(n)==12
        result=test_close(result,[name ' equal areas'],grid.weights,ones(12,1)/12,1e-14,0,...
                          'the twelve spherical pentagons are congruent');
    end

    % Evaluate the two axial moments
    x=cos(grid.betas);
    p6=(231*x.^6-315*x.^4+105*x.^2-5)/16;
    cube=((3*x.^2-1)/2).^3;
    result=test_close(result,[name ' P6'],grid.weights.'*p6,0,p6_tol(n),0,...
                      'P6 is orthogonal to the constant polynomial');
    result=test_close(result,[name ' P2 cubed'],grid.weights.'*cube,2/35,2*cube_tol(n)/35,0,...
                      'the axial third moment is the integral of P2 cubed over [0,1]');

end

end


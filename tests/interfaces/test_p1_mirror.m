% Test: interfaces/p1_mirror | P1 carbon mirror symmetry
% Checks the cubic mirror plane of three measured P1 tensors. Syntax:
%
%                     result=test_p1_mirror()
%
% Outputs:
%
%     result - site, tensor, and principal value checks
%
% talos@spindynamics.org

function result=test_p1_mirror()

% Reflection fixes the defect axis and each of these carbon sites
result=new_test_result('interfaces/p1_mirror','P1 carbon mirror symmetry',...
                       'the carbon tensors must share the site mirror plane.');

% Sorted principal values in Hz from Cox et al., Table 2, with the Peaker signs
values=1e6*[-26.488 -25.319 -22.771;
             30.921  31.662  40.292;
             10.618  10.638  14.153];
sites=[4 10 16];

% Allow roundoff from the frame rotations and symmetric eigensolver
tol=100*eps;
parameters.nitrogen='14N';
for v={'100','110','111'}

    % Obtain the public model and the crystal-to-laboratory rotation
    parameters.orientation=v{1};
    [sys,inter]=diamond_p1_13c(parameters);
    R=rotmat_align(v{1}-'0',[0 0 1]);
    for n=1:numel(sites)

        % Recover the representative site and its tensor in cubic axes
        k=sites(n);
        label=[v{1} ' ' sys.labels{k}];
        r=inter.coordinates{k}*R;
        A=R'*inter.coupling.matrix{1,k}*R;

        % Exchange y and z on the vector and on both tensor indices
        result=test_close(result,[label ' site'],r([1 3 2]),r,0,tol,...
                          'the site lies in the y=z plane.');
        result=test_close(result,[label ' tensor'],A([1 3 2],[1 3 2]),A,0,tol,...
                          'reflection must leave the hyperfine tensor invariant.');
        result=test_close(result,[label ' spectrum'],sort(eig(A)),values(n,:)',0,tol,...
                          'rotation must preserve the measured principal values.');

    end

end

end


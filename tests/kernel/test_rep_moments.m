% Test: kernel/rep_moments | Reduced repulsion grid moments
% Checks the hemisphere and octant powder grids. Syntax:
%
%                 result=test_rep_moments()
%
% Outputs:
%
%     result - normalisation and spherical harmonic residual checks
%
% At even rank, reflection across the equator removes odd orders.
% Octant reflection also removes the sine terms. Schmidt normalisation
% accounts for both signs of each non-zero order in the residual norm.

function result=test_rep_moments()

% Compare the quadratures on exactly the same nodes
result=new_test_result('kernel/rep_moments','Reduced repulsion grid moments',...
                       'clipped cell areas should reduce low-rank harmonic residuals');
folder=fileparts(which('grid_trian'));
for domain={'hem','oct'}

    % Visit every parent sphere size
    for n=100*2.^(0:8)

        % Read the reduced quadrature
        name=sprintf('rep_2ang_%dpts_%s.mat',n,domain{1});
        grid=load(fullfile(folder,name),'alphas','betas','gammas','weights');

        % Integer concatenation would round the angles passed to orientation
        angles=[grid.alphas grid.betas grid.gammas];
        result=test_true(result,[name ' angles'],isa(angles,'double'),...
                         'the assembled Euler angles must retain double precision');

        % Check the probability measure
        result=test_true(result,[name ' positive'],all(grid.weights>0),...
                         'each clipped cell has positive area');
        result=test_close(result,[name ' sum'],sum(grid.weights),1,1e-12,0,...
                          'the weights must sum to one on the reduced domain');

        % All non-constant spherical harmonics have zero spherical mean
        for k=[2 4 6]

            % Retain only the harmonics allowed by the reflections
            P=legendre(k,cos(grid.betas.'),'sch');
            Y=P(1:2:end,:).*exp(1i*(0:2:k).'*grid.gammas.');
            if strcmp(domain{1},'oct'), Y=real(Y); end

            % Compare the residual norms at this rank
            label=sprintf('%s rank %d',name,k);
            result=test_true(result,label,norm(Y*grid.weights)<norm(mean(Y,2)),...
                             'cell areas should outperform equal weights on the reduced grid');

        end

    end

end

end


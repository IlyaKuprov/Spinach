% Test: interfaces/proline_j | Proline ring scalar couplings
% Checks competing paths in a regular five-membered ring. Syntax:
%
%                     result=test_proline_j()
%
% Outputs:
%
%     result - checks on coupling multiplicity and values in Hz
%
% With 1.5 Angstrom sides only neighbours pass the 1.60 Angstrom
% cutoff. All four-site paths have zero torsion, so the Karplus
% curves give A+B+C, to within floating-point rounding.
%
% talos@spindynamics.org

function result=test_proline_j()

% Describe the ring closure check
result=new_test_result('interfaces/proline_j','Proline ring scalar couplings',...
                       'each ring diagonal carries one three-bond estimate.');

% Place the ring in the xy plane
angle=(0:4)'*2*pi/5;
radius=1.5/(2*sin(pi/5));
coords=num2cell(radius*[cos(angle) sin(angle) zeros(5,1)],2);
labels={'N';'CA';'CB';'CG';'CD'};

% Estimate all five bonds and five diagonals
J=guess_j_pro(ones(5,1),repmat({'PRO'},5,1),labels,coords);
present=~cellfun(@isempty,J);
result=test_true(result,'pair multiplicity',isequal(present+present',ones(5)-eye(5)),...
                 'each unordered pair must occupy exactly one cell, including zero estimates');

% Compare N-CB, N-CG, CA-CG, CA-CD, and CB-CD with the ring table and curves
J(~present)={0};
J=cell2mat(J);
J=J+J';
observed=[J(1,3) J(1,4) J(2,4) J(2,5) J(3,5)];
expected=[-1.1 -2.68 0 4.09 0];
result=test_close(result,'diagonals',observed,expected,eps(norm(expected)),0,...
                  'the three-bond estimates replace rather than add to two-bond estimates');

end


% Test: kernel/euler_inv | Euler angles of the inverse rotation
% Checks that the returned ZYZ angles reproduce the inverse rotation matrix,
% that rows are treated independently, and that malformed input is rejected.
% Syntax:
%
%                     result=test_euler_inv()
%
% Outputs:
%
%    result   - regression test result with explanatory messages
%
% talos@spindynamics.org

function result=test_euler_inv()

% Declare the test
result=new_test_result('kernel/euler_inv','Inverse rotation in Euler angles',...
                       'ZYZ Euler angles of the inverse rotation.');

% Two unrelated rotations
angles=[0.3 1.1 -2.0; -1.7 0.4 0.9];
inverse=euler_inv(angles);

% The matrix of the returned angles is the inverse of the original matrix
for n=1:2
    product=euler2dcm(inverse(n,1),inverse(n,2),inverse(n,3))*...
            euler2dcm(angles(n,1),angles(n,2),angles(n,3));
    result=test_close(result,sprintf('inverse rotation %d',n),product,eye(3),1e-13,0,...
                      'The returned angles undo the original rotation.');
end

% Applying the map twice returns the input
result=test_close(result,'involution',euler_inv(inverse),angles,0,0,...
                  'The inverse of the inverse is the original rotation.');

% Reject an array without three columns
rejected=false;
try
    euler_inv([0.1 0.2]);
catch err
    rejected=contains(err.message,'three columns');
end
result=test_true(result,'malformed input',rejected,...
                 'The input must have three columns.');

end


% Test: optimcon/rf_gain | Time-dependent complex RF gain and its Jacobian
% Checks two receiver-independent transmit channels with a different
% complex gain at each pulse node. Syntax:
%
%                     result=test_rf_gain()
%
% Outputs:
%    result   - regression test result with explanatory messages
%
% talos@spindynamics.org

function result=test_rf_gain()

% Declare the test
result=new_test_result('optimcon/rf_gain','Time-dependent complex RF gain and its Jacobian',...
                       'Multiply each transverse RF channel by its local complex gain.');

% Two times and two physical channels, including complete signal extinction
w=[1 2;3 4;5 6;7 8];
gain=[1i 0;2 -1+1i];
[delivered,J]=rf_gain(w,gain);
expected=[-3 0;1 0;10 -14;14 -2];
result=test_close(result,'quadrature blocks',delivered,expected,0,0,...
                  'Gain rotates and scales only the corresponding X,Y pair.');

% Test the full Jacobian against the independent real multiplication blocks
reference=blkdiag([0 -1;1 0],2*eye(2),zeros(2),[-1 -1;1 -1]);
result=test_close(result,'column-major derivative',full(J),reference,0,0,...
                  'Every real input column is mapped to its correct output components.');
result=test_true(result,'sparse Jacobian',issparse(J),...
                 'The Jacobian must not allocate a dense space-time array.');

% A real gain must not mix quadratures in a value-only call
result=test_close(result,'real gain',rf_gain(w,ones(2)),w,0,0,...
                  'An undistorted field leaves both coordinates unchanged.');

% Reject a missing gain row instead of broadcasting between different nuclei
rejected=false;
try

    rf_gain(w,gain(1,:));
catch err

    rejected=contains(err.message,'one row per channel');

end
result=test_true(result,'malformed gain',rejected,...
                 'A separate complex gain is required for every channel and node.');

end



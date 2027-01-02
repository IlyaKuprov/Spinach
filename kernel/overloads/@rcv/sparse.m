% Converts an RCV sparse matrix into a Matlab sparse 
% matrix. Syntax:
%                      A=sparse(A)
%
% Parameters:
%
%    A   - RCV sparse matrix
%
% Outputs:
%
%    A   - Matlab sparse matrix
%
% m.keitel@soton.ac.uk
%
% <https://spindynamics.org/wiki/index.php?title=rcv/sparse.m>

function A=sparse(A)

% Check consistency
grumble(A);

% Let the stored triplets determine the device even for empty matrices
A=sparse(A.row,A.col,A.val,A.numRows,A.numCols);

end

% Consistency enforcement
function grumble(A)
if ~isa(A,'rcv')
    error('the input must be an RCV sparse matrix.');
end
end

% Working 16 hours a day, 7 days a week, 52 weeks
% in a year, and people still calling me lucky.
%
% Elon Musk


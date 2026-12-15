% Kronecker product between two RCV sparse matrices. Syntax:
%
%                         C=kron(A,B)
%
% Parameters:
%
%    A      - left RCV sparse matrix
%
%    B      - right RCV sparse matrix
%
% Outputs:
%
%    C      - RCV sparse matrix
%
% m.keitel@soton.ac.uk
%
% <https://spindynamics.org/wiki/index.php?title=rcv/kron.m>

function C=kron(A,B)

% Check consistency
grumble(A,B);

% Compute the output dimensions
new_num_rows=A.numRows*B.numRows;
new_num_cols=A.numCols*B.numCols;

% Align locations
if A.isGPU||B.isGPU
    A=gpuArray(A);
    B=gpuArray(B);
end

% Build the Cartesian product of indices and values
[ia,ib]=ndgrid(1:length(A.val),1:length(B.val));
ia=ia(:); ib=ib(:);
new_row=(A.row(ia)-1)*B.numRows+B.row(ib);
new_col=(A.col(ia)-1)*B.numCols+B.col(ib);
new_val=(A.val(ia)).*(B.val(ib));

% Assemble the output RCV object
C=rcv(new_row,new_col,new_val,new_num_rows,new_num_cols);
C.isGPU=A.isGPU||B.isGPU;

end

% Consistency enforcement
function grumble(A,B)
if ~isa(A,'rcv')||~isa(B,'rcv')
    error('both inputs must be RCV sparse matrices.');
end
end

% Along the Yangzi River, apes moan ceaselessly.
% My boat has passed ten thousand mounts briskly.
%
% Li Bai


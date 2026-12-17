% Computes a Hermitian conjugate of a matrix in a tensor train
% representation. Syntax:
%
%                   ttrain=ctranspose(ttrain)
%
% Parameters:
%
%    ttrain - tensor train representation of a matrix
%
% Outputs:
%
%    ttrain - Hermitian conjugate of the input tensor train
%
% d.savostyanov@soton.ac.uk
% ilya.kuprov@weizmann.ac.il
%
% <https://spindynamics.org/wiki/index.php?title=ttclass/ctranspose.m>

function ttrain=ctranspose(ttrain)

% Read tensor sizes and ranks 
[ncores,ntrains]=size(ttrain.cores);

% Swap the middle dimensions of all cores
for n=1:ntrains
    for k=1:ncores
        ttrain.cores{k,n}=permute(ttrain.cores{k,n},[1 3 2 4]);
    end
end

% Conjugate the result
ttrain=conj(ttrain);

end

% What gives the artist real prestige is his imitators.
%
% Igor Stravinsky
%
% #NGRUM


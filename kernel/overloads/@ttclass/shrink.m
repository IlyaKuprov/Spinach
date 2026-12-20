% Approximates a given tensor train with lower TT-ranks. Syntax:
%
%                         ttrain=shrink(ttrain)
%
% Parameters:
%
%    ttrain - a tensor train object
%
% Outputs:
%
%    ttrain - tensor train recompressed from right to left after
%             left-to-right orthogonalisation, or a numeric scalar
%             if the train is nonzero and all physical modes are
%             singletons
%
% Note: a zero train requires equal row and column sizes at each
% core and returns a zero tensor train without recompression.
%
% d.savostyanov@soton.ac.uk
% ilya.kuprov@weizmann.ac.il
%
% <https://spindynamics.org/wiki/index.php?title=ttclass/shrink.m>

function ttrain=shrink(ttrain)

% Read train sizes
[d,~]=size(ttrain.cores);

% Summation
ttrain=pack(ttrain);

% Left-to-right orthogonalisation
ttrain=ttort(ttrain,+1);

% Check the norm and escape if the object is zero
nrm=ttrain.coeff*norm(ttrain.cores{d,1}(:),2);
if nrm==0, ttrain=0*unit_like(ttrain); return; end

% Truncation
ttrain=truncate(ttrain);

% Convert to a scalar if appropriate
if all(all(cellfun(@(x)size(x,2),ttrain.cores)==1))&&...
   all(all(cellfun(@(x)size(x,3),ttrain.cores)==1))
    ttrain=full(ttrain);
end
    
end

% It's a tough life, being small and delicious.
%
% A Russian saying


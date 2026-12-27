% Test: interfaces/gparse_link1 | Gaussian Link1 completion
% Checks termination status across Gaussian route echoes. Syntax:
%
%                   result=test_gparse_link1()
%
% Outputs:
%
%     result - completion and warning checks for the last job

function result=test_gparse_link1()

% Start a second job without a Gaussian startup banner
result=new_test_result('interfaces/gparse_link1','Gaussian Link1 completion',...
                       'a completed job precedes a second route echo');
filename=[tempname '.log'];
termination="Normal termination of Gaussian 16";
lines=["----";"#p hf/sto-3g";termination;"----";"#p nmr hf/sto-3g"];
writelines(lines,filename);
cleanup=onCleanup(@()delete(filename));

% Check the truncated log
lastwarn('');
props=gparse(filename);
result=test_true(result,'unfinished job',~props.complete&&~props.error&&...
                 strcmp(lastwarn,'Gaussian import: incomplete log detected.'),...
                 'a new route invalidates the previous termination');

% Complete the second job
writelines([lines;termination],filename);
lastwarn('');
props=gparse(filename);
result=test_true(result,'finished job',props.complete&&~props.error&&isempty(lastwarn),...
                 'normal termination of the last job clears the warning');

end


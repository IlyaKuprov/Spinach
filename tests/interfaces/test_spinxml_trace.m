% Test: interfaces/spinxml_trace | SpinXML coupling traces
% Checks the trace limits in all four SpinXML frequency units. Syntax:
%
%                       result=test_spinxml_trace()
%
% Outputs:
%
%     result - test outcome and diagnostic messages

function result=test_spinxml_trace()

% Specify the interactions and physical scales
result=new_test_result('interfaces/spinxml_trace','SpinXML coupling traces',...
                       'Trace limits apply in Hz before adding scalar coupling.');
kinds={'dipolar','quadrupolar','zfs'};
units={'Hz','kHz','MHz','GHz'};
scales=[1 1e3 1e6 1e9];
spins={'<spin id="1" isotope="1H"/><spin id="2" isotope="1H"/>',...
       '<spin id="1" isotope="14N"/>','<spin id="1" isotope="E3"/>'};
pair={' spin_b="2"','',''};
scalar=['<interaction kind="jcoupling" id="1" units="Hz" spin_a="1" spin_b="2">'...
        '<scalar iso="7"/></interaction>'];
file_name=[tempname() '.sxml'];
remove_file=onCleanup(@()delete(file_name));

% Write equivalent principal values in each unit
for n=1:numel(kinds)

    % Vary the frequency unit
    for k=1:numel(units)

        % Distinguish the two trace limits
        for residual=[0 1e-3 3]

            % Include an independent scalar coupling for the proton pair
            file_id=fopen(file_name,'w');
            fprintf(file_id,'<spin_system>%s',spins{n});
            if n==1, fprintf(file_id,'%s',scalar); end
            fprintf(file_id,'<interaction kind="%s" id="2" units="%s" spin_a="1"%s>',...
                            kinds{n},units{k},pair{n});
            fprintf(file_id,'<eigenvalues xx="%.17g" yy="%.17g" zz="%.17g"/>',...
                            [1000 1000 residual-2000]/scales(k));
            fprintf(file_id,'<orientation><euler_angles alpha="0" beta="0" gamma="0"/></orientation>');
            fprintf(file_id,'</interaction></spin_system>');
            fclose(file_id);

            % Check the imported tensor or the specific trace error
            label=sprintf('%s %s, trace %g Hz',kinds{n},units{k},residual);
            if (residual==0)||((n==1)&&(residual<1e-2))

                % Recover the full tensor in Hz
                [~,inter]=x2spinach(file_name,{});
                expected=diag([1000 1000 residual-2000])+7*(n==1)*eye(3);
                result=test_true(result,label,...
                                 norm(inter.coupling.matrix{1,end}-expected,'fro')<1e-9,...
                                 'The tensor in Hz includes any scalar coupling.');

            else

                % Reject only the expected trace violation
                rejected=false();
                try
                    x2spinach(file_name,{});
                catch exception
                    if ~contains(exception.message,'not traceless'), rethrow(exception); end
                    rejected=true();
                end

                % Record the trace decision
                result=test_true(result,label,rejected,'The trace exceeds its limit in Hz.');

            end

        end

    end

end

end


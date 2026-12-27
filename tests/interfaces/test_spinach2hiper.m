% Test: interfaces/spinach2hiper | HiPER waveform export
% Checks unit conversions for integer waveform inputs. Syntax:
%
%                  result=test_spinach2hiper()
%
% Outputs:
%
%    result - regression checks on the exported CSV rows
%
% talos@spindynamics.org

function result=test_spinach2hiper()

% Check consistency
grumble();

% Compare signed fractional MHz offsets and a whole MHz control
result=new_test_result('interfaces/spinach2hiper','HiPER waveform export',...
                       'integer inputs retain fractional units during export.');
base=tempname();
file=[base '.csv'];
cleanup=onCleanup(@()delete(file));
for f=[250000 -250000 1000000]

    % Check every column for both numeric classes
    for off={int32(f),f}
        spinach2hiper(base,1,0,off{1},1e-8);
        result=test_true(result,sprintf('%s %d Hz',class(off{1}),f),...
                         isequal(readmatrix(file),[0 f/1e6 0 1]),...
                         'the offset is exported in MHz');
    end

end

% Compare integer phases and durations with floating-point inputs
spinach2hiper(base,[1 0.5],[1 -1],0,1);
reference=readmatrix(file);
spinach2hiper(base,[1 0.5],int8([1 -1]),0,uint8(1));
result=test_true(result,'phase and timing',isequal(readmatrix(file),reference),...
                 'degrees and slice times match the double input case');

end

% Consistency enforcement
function grumble()
end


% Reads a Pulseq 1.4.1 text sequence for pulseq_acquire. Syntax:
%
%                    seq=pulseq_read(filename)
%
% Parameters:
%
%    filename - local .seq file name, character row or string scalar
%
% Outputs:
%
%    seq - block rows [id duration rf gx gy gz adc extension], with
%          event references resolved to row numbers (zero for none).
%          RF rows contain [id Hz magnitude phase time delay Hz rad
%          width], where magnitude and phase index seq.shapes (turns
%          for phase), time is the original time shape ID, and width
%          is the sample hold time. Trap rows contain [id Hz/m rise
%          flat fall delay], ADC rows [id count dwell delay Hz rad].
%          All durations and delays are in half-nanosecond ticks.
%
% Only resonant RF on the default raster or two-point constant pulses,
% trapezoids, and resonant acquisition are supported. See Pulseq file
% specification 1.4.1, sections on events, timing, and shape compression.
%
% talos@spindynamics.org
%
% <https://spindynamics.org/wiki/index.php?title=pulseq_read.m>

function seq=pulseq_read(filename)

% Check consistency
grumble(filename);

% Separate the event libraries
lines=strip(readlines(filename));
lines(lines==""|startsWith(lines,"#"))=[];
heads=find(startsWith(lines,"["));
names=lines(heads);
limits=[heads;numel(lines)+1];
if isempty(heads)||(heads(1)~=1)||(numel(unique(names))~=numel(names))
    error('missing or duplicate Pulseq section.');
end

% Collect sections before resolving references
tables=["[BLOCKS]","[RF]","[TRAP]","[ADC]"];
widths=[8 8 6 6];
data={zeros(0,8),zeros(0,8),zeros(0,6),zeros(0,6)};
shapes=strings(0,1);
rasters=["BlockDurationRaster","RadiofrequencyRasterTime",...
         "GradientRasterTime","AdcRasterTime"];
ticks=zeros(1,4);
for n=1:numel(names)

    % Extract the current section
    rows=lines(heads(n)+1:limits(n+1)-1);
    switch names(n)

        case "[VERSION]"

            % Require the exact supported grammar
            if ~isequal(regexprep(rows,'\s+',' '),["major 1";"minor 4";"revision 1"])
                error('only Pulseq version 1.4.1 is supported.');
            end

        case "[DEFINITIONS]"

            % Convert raster lengths from seconds to integer ticks
            for k=1:4

                % Identify the unique definition
                matches=rows(startsWith(regexprep(rows,'\s+',' '),rasters(k)+" "));
                if ~isscalar(matches)
                    error('missing or duplicate %s.',rasters(k));
                end

                % Allow only conversion round-off
                value=2e9*str2double(strip(extractAfter(matches,rasters(k))));
                if ~isreal(value)||~isfinite(value)||(value<1)||...
                   (value>flintmax)||(abs(value-round(value))>eps(value))
                    error('invalid half-nanosecond raster: %s.',rasters(k));
                end
                ticks(k)=round(value);

            end

        case "[SHAPES]"

            % Decode after the block table is available
            shapes=rows;

        case "[SIGNATURE]"

            % No signature verification
            continue

        otherwise

            % Read strictly rectangular numeric records
            idx=find(names(n)==tables);
            if isempty(idx)
                error('unsupported Pulseq section %s.',names(n));
            end
            values=str2double(split(regexprep(rows,'\s+',' ')," ",2));
            if ~isreal(values)||any(~isfinite(values),'all')||...
               (size(values,2)~=widths(idx))
                error('invalid %s records.',names(n));
            end

            % Check identifiers before indexing
            ids=values(:,1);
            if any(ids<1|ids~=fix(ids)|ids>flintmax)||...
               (numel(unique(ids))~=numel(ids))
                error('invalid or duplicate ID in %s.',names(n));
            end
            data{idx}=values;

    end

end

% Check compulsory sections
[blocks,rf,trap,adc]=data{:};
if ~any(names=="[VERSION]")||any(ticks==0)||isempty(blocks)
    error('missing Pulseq version, rasters, or blocks.');
end

% Resolve library indices without allocating up to the largest ID
if any(blocks<0|blocks~=fix(blocks)|blocks>flintmax,'all')
    error('block fields must be non-negative integers.');
end
bad=find(blocks(:,8)~=0,1);
if ~isempty(bad)
    error('block %g: unsupported extension %g.',blocks(bad,1),blocks(bad,8));
end
libraries=[2 3 3 3 4];
for k=3:7

    % Zero denotes an idle channel
    [found,index]=ismember(blocks(:,k),data{libraries(k-2)}(:,1));
    bad=find(~found&blocks(:,k)~=0,1);
    if ~isempty(bad)
        error('block %g: unknown event %g.',blocks(bad,1),blocks(bad,k));
    end
    blocks(:,k)=index;

end

% Keep all absolute clock positions exactly representable
blocks(:,2)=blocks(:,2)*ticks(1);
if sum(blocks(:,2))>=flintmax
    error('sequence duration exceeds exact tick range.');
end

% Decode raw samples or runs of first differences
starts=find(startsWith(shapes,"shape_id"));
limits=[starts;numel(shapes)+1];
ids=zeros(numel(starts),1);
wave=cell(numel(starts),1);
if ~isempty(shapes)&&(isempty(starts)||(starts(1)~=1))
    error('missing shape ID.');
end
for n=1:numel(starts)

    % Read the shape header
    rows=regexprep(shapes(starts(n):limits(n+1)-1),'\s+',' ');
    if (numel(rows)<3)||~startsWith(rows(1),"shape_id ")||...
       ~startsWith(rows(2),"num_samples ")
        error('invalid Pulseq shape header.');
    end
    ids(n)=str2double(extractAfter(rows(1),"shape_id "));
    count=str2double(extractAfter(rows(2),"num_samples "));
    values=str2double(rows(3:end));

    % Check the shape data
    fields=[ids(n);count];
    if ~isreal(fields)||any(~isfinite(fields)|fields<1|fields~=fix(fields)|fields>flintmax)||...
       ~isreal(values)||any(~isfinite(values))
        error('invalid Pulseq shape data.');
    end

    % Equal lengths mean uncompressed data in version 1.4.1
    if numel(values)==count

        % Store the original waveform
        wave{n}=values;

    else

        % Decode run lengths before allocating the waveform
        runs=ones(size(values));
        k=1;
        while k<numel(values)

            % A repeated difference introduces a run
            if values(k)==values(k+1)

                % The third entry counts additional copies
                if (k+2>numel(values))||(values(k+2)<0)||(values(k+2)~=fix(values(k+2)))
                    error('invalid run in shape %g.',ids(n));
                end
                runs(k:k+2)=[values(k+2)+2;0;0];
                k=k+3;

            else

                % Single difference
                k=k+1;

            end

        end

        % Integrate the expanded differences
        if sum(runs)~=count
            error('wrong length in shape %g.',ids(n));
        end
        wave{n}=cumsum(repelem(values,runs));

    end

end
if numel(unique(ids))~=numel(ids)
    error('duplicate Pulseq shape ID.');
end

% Convert microseconds and nanoseconds to ticks
rf(:,6)=2000*rf(:,6);
trap(:,3:6)=2000*trap(:,3:6);
adc(:,3:4)=adc(:,3:4).*[2 2000];
rf(:,9)=zeros(size(rf,1),1);
lengths=zeros(size(rf,1),1);
for n=1:size(rf,1)

    % Resolve the RF shape indices
    [found,index]=ismember(rf(n,3:5),ids);
    if ~all(found(1:2))||(~found(3)&&(rf(n,5)~=0))
        error('unknown shape in RF event %g.',rf(n,1));
    end
    rf(n,3:4)=index(1:2);
    mag=wave{index(1)};
    phase=wave{index(2)};
    if numel(mag)~=numel(phase)
        error('inconsistent shapes in RF event %g.',rf(n,1));
    end

    % Use a full cell hold or one rectangular pulse
    if index(3)==0

        % Uniform sampling
        rf(n,9)=ticks(2);
        lengths(n)=numel(mag)*ticks(2);

    else

        % The explicit endpoints must specify a constant field
        times=wave{index(3)}*ticks(2);
        if (numel(times)~=2)||(times(1)~=0)||(times(2)<=0)||...
           (times(2)~=fix(times(2)))||(numel(mag)~=2)||...
           (mag(1)~=mag(2))||(mod(phase(2)-phase(1),1)~=0)
            error('unsupported time shape in RF event %g.',rf(n,1));
        end
        rf(n,9)=times(2);
        lengths(n)=times(2);

    end

end

% Validate occupied intervals, including the final half dwell
ends={rf(:,6)+lengths,sum(trap(:,3:6),2),adc(:,4)+adc(:,2).*adc(:,3)};
invalid={rf(:,7)~=0|rf(:,6)<0|mod(rf(:,6),ticks(2))~=0,...
         any(trap(:,3:6)<0|mod(trap(:,3:6),ticks(3))~=0,2),...
         adc(:,5)~=0|adc(:,2)<1|adc(:,2)~=fix(adc(:,2))|adc(:,3)<=0|...
         adc(:,4)<0|mod(adc(:,3),2)~=0|any(mod(adc(:,3:4),ticks(4))~=0,2)};
for k=3:7

    % Compare each occurrence with its own block
    lib=libraries(k-2);
    rows=find(blocks(:,k)~=0);
    idx=blocks(rows,k);
    bad=find(invalid{lib-1}(idx)|ends{lib-1}(idx)>blocks(rows,2),1);
    if ~isempty(bad)
        error('block %g: invalid, offset, or overlong %s event %g.',...
              blocks(rows(bad),1),tables(lib),data{lib}(idx(bad),1));
    end

end

% Return compact libraries
seq.blocks=blocks;
seq.rf=rf;
seq.shapes=wave;
seq.trap=trap;
seq.adc=adc;

end

% Consistency enforcement
function grumble(filename)
if ~isStringScalar(filename)&&~(ischar(filename)&&isrow(filename))
    error('filename must be a character row or a string scalar.');
end
if ~isfile(filename)
    error('Pulseq file not found.');
end
end


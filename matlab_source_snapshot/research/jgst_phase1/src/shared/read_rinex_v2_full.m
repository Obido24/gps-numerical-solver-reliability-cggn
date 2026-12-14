function [Site_Info, ObsData] = read_rinex_v2_full(rinexPath)
% Strict RINEX 2 observation reader. Values retain their declared units.
% Event records are skipped according to their record count; no observable
% is synthesized (in particular, carrier phase is never used as code).
fid=fopen(rinexPath,'rt'); if fid<0, error('RINEX:Open','Cannot open %s',rinexPath); end
cleaner=onCleanup(@() fclose(fid)); %#ok<NASGU>
Site_Info=struct('Name','','ObsTypes',{{}},'NumObs',0,'approxPos',[NaN NaN NaN], ...
    'timeSystem','GPS','interval_s',NaN,'firstObservation',NaT,'header',{{}});
types={}; headerDone=false;
while true
    line=fgetl(fid); if ~ischar(line), error('RINEX:Header','Missing END OF HEADER'); end
    label=''; if length(line)>=61, label=strtrim(line(61:end)); end
    Site_Info.header{end+1,1}=line;
    switch label
        case 'MARKER NAME', Site_Info.Name=strtrim(line(1:min(60,end)));
        case '# / TYPES OF OBSERV'
            n=str2double(strtrim(line(1:6))); if ~isfinite(n), error('RINEX:Types','Invalid observable count'); end
            types=readTypes(fid,line,n);
        case 'APPROX POSITION XYZ'
            if length(line)<42, error('RINEX:Position','Short approximate position record'); end
            Site_Info.approxPos=[str2double(line(1:14)) str2double(line(15:28)) str2double(line(29:42))];
        case 'TIME OF FIRST OBS'
            v=sscanf(line(1:min(43,end)),'%f'); if numel(v)>=6, Site_Info.firstObservation=datetime(v(1),v(2),v(3),v(4),v(5),v(6)); end
            if length(line)>=56 && ~isempty(strtrim(line(49:56))), Site_Info.timeSystem=strtrim(line(49:56)); end
        case 'INTERVAL', Site_Info.interval_s=str2double(strtrim(line(1:min(10,end))));
        case 'END OF HEADER', headerDone=true; break
    end
end
if ~headerDone || isempty(types), error('RINEX:Header','Incomplete observation header'); end
Site_Info.ObsTypes=types(:); Site_Info.NumObs=numel(types);
records=struct('Time',{},'Sat',{},'Obs',{},'LLI',{},'SSI',{},'EpochFlag',{},'ObservationID',{});
counts=struct('epochs',0,'event_epochs',0,'satellite_records',0,'malformed',0);
while true
    line=fgetl(fid); if ~ischar(line), break; end
    if isempty(strtrim(line)), continue; end
    if length(line)<32, counts.malformed=counts.malformed+1; continue; end
    try
        yy=str2double(line(2:3)); if yy<80, yr=2000+yy; else, yr=1900+yy; end
        mo=str2double(line(5:6)); dd=str2double(line(8:9)); hh=str2double(line(11:12)); mm=str2double(line(14:15)); sec=str2double(line(16:26));
        flag=str2double(line(29:29)); ns=str2double(line(30:32));
        if any(~isfinite([yr mo dd hh mm sec flag ns])) || ns<0 || ns~=fix(ns), error('bad epoch'); end
        % Construct with whole seconds and add fractional seconds without truncation.
        t=datetime(yr,mo,dd,hh,mm,floor(sec))+seconds(sec-floor(sec));
    catch
        counts.malformed=counts.malformed+1; continue
    end
    counts.epochs=counts.epochs+1;
    if flag>1
        counts.event_epochs=counts.event_epochs+1;
        for q=1:ns, if ~ischar(fgetl(fid)), break; end, end
        continue
    end
    sats={}; need=ns;
    while need>0
        chunk=line; if length(chunk)>32, chunk=chunk(33:end); else, chunk=''; end
        nHere=floor(length(chunk)/3); nTake=min(need,nHere);
        for q=1:nTake, id=strtrim(chunk((q-1)*3+1:q*3)); if isempty(id), id='  '; end; sats{end+1,1}=id; end %#ok<AGROW>
        need=ns-numel(sats); if need>0, line=fgetl(fid); if ~ischar(line), error('RINEX:Body','Truncated satellite continuation'); end; end
    end
    for s=1:ns
        vals=nan(1,Site_Info.NumObs); lli=nan(1,Site_Info.NumObs); ssi=nan(1,Site_Info.NumObs); consumed=0;
        while consumed<Site_Info.NumObs
            obsline=fgetl(fid); if ~ischar(obsline), error('RINEX:Body','Truncated observation record'); end
            for k=1:5
                j=consumed+k; a=(k-1)*16+1; if j>Site_Info.NumObs, break; end
                if length(obsline)>=a+13
                    z=strtrim(obsline(a:a+13)); if ~isempty(z), vals(j)=str2double(z); end
                    if length(obsline)>=a+14 && obsline(a+14)~=' ', lli(j)=str2double(obsline(a+14)); end
                    if length(obsline)>=a+15 && obsline(a+15)~=' ', ssi(j)=str2double(obsline(a+15)); end
                end
            end
            consumed=consumed+5;
        end
        counts.satellite_records=counts.satellite_records+1;
        r.Time=t; r.Sat=sats{s}; r.Obs=vals; r.LLI=lli; r.SSI=ssi; r.EpochFlag=flag;
        r.ObservationID=sprintf('%s|%s|%s|%04d',Site_Info.Name,datestr(t,30),sats{s},s); records(end+1,1)=r; %#ok<AGROW>
    end
end
ObsData=struct('records',records,'GPS',records([]),'GLONASS',records([]),'counts',counts,'types',{types});
if ~isempty(records), isgps=arrayfun(@(r) ~isempty(r.Sat)&&r.Sat(1)=='G',records); isglo=arrayfun(@(r) ~isempty(r.Sat)&&r.Sat(1)=='R',records); ObsData.GPS=records(isgps); ObsData.GLONASS=records(isglo); end
end

function types=readTypes(fid,line,n)
types={};
while true
    endcol=min(length(line),60);
    for p=7:6:endcol-2, token=strtrim(line(p:min(p+5,endcol))); if ~isempty(token), types{end+1,1}=token; end, end %#ok<AGROW>
    if numel(types)>=n, break; end
    line=fgetl(fid); if ~ischar(line), error('RINEX:Types','Truncated observable type continuation'); end
    if length(line)>=61 && ~strcmp(strtrim(line(61:end)),'# / TYPES OF OBSERV'), error('RINEX:Types','Malformed observable continuation'); end
end
types=types(1:n);
end

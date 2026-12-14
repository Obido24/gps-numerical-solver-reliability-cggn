function [value_s,reason]=interpolate_precise_clock(series,t)
% Linear interpolation of a satellite's precise RINEX CLK offset in seconds.
% Queries outside coverage or across a gap wider than 30.001 s are rejected.
value_s=NaN;reason='missing_clock';ts=series.times;
if isempty(ts)||t<ts(1)||t>ts(end),reason='coverage';return,end
u=seconds(t-ts(1));s=series.secondsFromFirst;lo=1;hi=numel(s);
while hi-lo>1,m=floor((lo+hi)/2);if s(m)<=u,lo=m;else,hi=m;end,end
% Exact samples are valid even when the interval on either side is a gap.
% Compare the datetime values themselves: an arbitrary sub-microsecond
% elapsed-time tolerance can snap a nearby interior query onto a sample.
if t==ts(lo),value_s=series.offset_s(lo);reason='';return,end
if t==ts(hi),value_s=series.offset_s(hi);reason='';return,end
if hi<=lo||s(hi)-s(lo)>30.001,reason='clock_gap';return,end
value_s=series.offset_s(lo)+(u-s(lo))/(s(hi)-s(lo))*(series.offset_s(hi)-series.offset_s(lo));
if isfinite(value_s),reason='';end
end

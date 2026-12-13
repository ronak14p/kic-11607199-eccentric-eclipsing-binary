"""Audit common output fields with numerical tolerances."""
import json,math,sys
def compare(x,y,path=''):
    if isinstance(x,list):
        if len(x)!=len(y): raise ValueError(path)
        return sum(compare(a,b,path+'/'+str(i)) for i,(a,b) in enumerate(zip(x,y)))
    if isinstance(x,dict):
        return sum(compare(v,y[k],path+'/'+k) for k,v in x.items() if k not in ('half_start','width') or path=='/timing')
    if not math.isclose(x,y,rel_tol=1e-13,abs_tol=1e-8 if abs(x)>.01 else 1e-15):raise ValueError((path,x,y))
    return 1
x,y=[json.load(open(f)) for f in (sys.argv[1:] or ['primary.json','independent.json'])]
total=compare(x,y)
for key in ['K0','K1']:
    total+=compare(x[key]['width'],[r[1:] for r in y[key]['check']])
total+=compare(x['K1']['half_start'],[r[0] for r in y['K1']['check']])
print(total,'common numbers agree. Alternate triangle lag',y['timing']['triangle_single_pixel'],'min')
print('TESS',y['tess_lag'])

direct=x['B_only']
if len(direct['lags_min'])!=18 or direct['sign'][:2]!=[18,18]:
    raise ValueError('incomplete B-only lag check')
methods=[x['timing']['lag_min'],direct['lag_min'],y['timing']['triangle_single_pixel']]
print('B only',direct['lag_min'],'+/-',direct['se_min'],'min (SE), 18/18 negative')
print('Three-method spread',max(methods)-min(methods),'min')
print('Welch',x['welch'],'TESS primary O-C',x['primary_oc'],'Joint fit',x['joint'])
print('Prewhitened TESS',x['prewhitened']['lag_min'],'+/-',x['prewhitened']['se_min'],'min')

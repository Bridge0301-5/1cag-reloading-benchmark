"""Score archived reloading trajectories. Requires Python 3.9+ and NumPy."""
import argparse
import csv
import json
from pathlib import Path
from collections import Counter, defaultdict
import numpy as np

HERE = Path(__file__).resolve().parent
DATA = HERE / "data"
Q = ["D_nm", "AB_nm", "AC_nm", "BC_nm"]
COL = ["branchwise_central_nm", "central_history_contrast_nm", "endpoint_history_contrast_nm"]
PAIRS = [1, 2, 3, 4, 5]
SHORT = list(range(1,11))
FULL = [i / 2 for i in range(1,151)]

def rows(name):
    with (DATA/name).open(encoding="utf-8-sig",newline="") as f:
        return list(csv.DictReader(f))

def read_series(name, rod=False):
    result = defaultdict(dict)
    for r in rows(name):
        k = ((r['model'],) if rod else (r['comparison'],r['model'],r['stream'])) + (int(r['preparation']),r['history'])
        t = float(r['time_ps'])
        if t in result[k]: raise ValueError(f"Duplicate record: {k}, {t}")
        result[k][t] = [float(r[v]) for v in Q]
    return result

def change(series, prefix, pairs, times):
    # Each trajectory is centered independently using its own time-zero vector.
    def centered(pair, history):
        d = series[prefix+(pair,history)]
        return np.array([d[t] for t in times]) - d[0]
    return np.array([[centered(p,'H'),centered(p,'L')] for p in pairs])

def rms(a):
    return float(np.sqrt(np.mean(a*a)))

def score(error):
    # [preparation, H/L, time, D/AB/AC/BC]
    hist = error[:,1] - error[:,0]
    return [rms(error[:,:,:,1:]), rms(hist[:,:,1:]), rms(hist[:,:,0])]

def components(error):
    # [time, D/AB/AC/BC]; separate errors by observable and preserve signs.
    for j, label in enumerate(['D','AB','AC','BC','central_pooled']):
        e = error[:,1:] if j==4 else error[:,j]
        yield label,rms(e),float(np.mean(e))

def dump_csv(out,name,keys,entries):
    with (out/name).open('w',encoding='utf-8',newline='') as f:
        w = csv.writer(f,lineterminator='\n')
        w.writerow(keys)
        w.writerows(entries)

def main(out):
    out.mkdir(parents=True,exist_ok=True)
    cg = read_series('geometry_cg_and_aa_nm.csv')
    rods = read_series('geometry_rods_and_aa_nm.csv',True)
    aa = change(cg,('reference','AA','AA'),PAIRS,SHORT)
    aa_rod = change(rods,('AA',),PAIRS,SHORT)
    np.testing.assert_allclose(aa,aa_rod,rtol=0,atol=1e-7)
    pred = {m:change(cg,('fixed',m,'F0'),PAIRS,SHORT) for m in ('P0','Tiny56')}
    table = {'hold_start':score(-aa)}
    rodout = []
    for tag,times in [('1-10ps',SHORT),('0.5-75ps',FULL)]:
        reference = change(rods,('AA',),PAIRS,times)
        for model in ['diagonal_archive','diagonal_free','coupled_spd']:
            err = change(rods,(model,),PAIRS,times)-reference
            band = score(err)
            if tag=='1-10ps' and model!='diagonal_free': table[model]=band
            rodout.append([tag,model,'pooled',*band])
            for i,p in enumerate(PAIRS):
                rodout.append([tag,model,p,*score(err[i:i+1])])
    table['P0'] = score(pred['P0']-aa)
    table['P19'] = [None]*3
    table['Tiny56'] = score(pred['Tiny56']-aa)
    dump_csv(out,'table2.csv',['model',*COL],([k,*v] for k,v in table.items()))
    dump_csv(out,'rod_windows.csv',['window','model','preparation',*COL],rodout)
    u = pred['Tiny56'][:,:,:,1:] - pred['P0'][:,:,:,1:]
    c2 = np.sum(((u[:,1]+u[:,0])/2)**2,axis=(0,1))
    d2 = np.sum(((u[:,1]-u[:,0])/2)**2,axis=(0,1))
    mode=[]
    for edge,a,b in zip(['AB','AC','BC','pooled'],[*c2,float(c2.sum())],[*d2,float(d2.sum())]):
        mode.append([edge,a,b,100*a/(a+b)])
    dump_csv(out,'fixed_common_mode.csv',['edge','common_ss_nm2','diff_ss_nm2','common_percent'],mode)
    detail=[]; streams=[]; spread=[]; by_stream={}
    def details(m,prep,st,err,group):
        # This routine takes one preparation; history contrast = L minus H.
        for h,e in [('H',err[0]),('L',err[1]),('L-H',err[1]-err[0])]:
            for label,mag,signed in components(e): detail.append([group,m,prep,st,h,label,mag,signed])
    for m in ('P0','Tiny56'):
        err3=[]
        for st,pairs in [('F0',PAIRS),('R1',[3,5]),('R2',[3,5])]:
            e=change(cg,('fixed',m,st),pairs,SHORT)-aa[[p-1 for p in pairs]]
            for i,p in enumerate(pairs):
                details(m,p,st,e[i],'fixed')
                streams.append([m,p,st,*score(e[i:i+1])])
                by_stream[m,p,st]=score(e[i:i+1])
            err3.append(e[[2,4]] if st=='F0' else e)
        em=np.mean(err3,axis=0)
        streams.append([m,'pooled_3_5','mean_response_F0_R1_R2',*score(em)])
        for i,p in enumerate([3,5]):
            details(m,p,'mean_response_F0_R1_R2',em[i],'fixed')
            streams.append([m,p,'mean_response_F0_R1_R2',*score(em[i:i+1])])
            values=np.array([by_stream[m,p,k] for k in ('F0','R1','R2')])
            for j,name in enumerate(COL):
                spread.append([m,p,name,3,float(values[:,j].mean()),float(values[:,j].std(ddof=1)),float(values[:,j].min()),float(values[:,j].max())])
    dump_csv(out,'fixed_by_stream.csv',['model','preparation','stream',*COL],streams)
    dump_csv(out,'fixed_score_spread.csv',['model','preparation','metric','n_streams','mean_stream_RMSE_nm','sample_SD_nm','min_nm','max_nm'],spread)
    scores=rows('static_heldout_force.csv')
    foldout=[];summary=[];fsview={};rr={}
    for n in [16,48]:
        for design in ('one','four'):
            for m in ('P0','P19','Tiny56'):
                tag='refit_baseline' if m=='P0' else f'refit_N{n}_{design}'
                states=[r for r in scores if int(r['n_train'])==n and r['model']==m and r['design']==design]
                assert len(states)==5
                fixed={int(r['fold']):float(r['static_MSE']) for r in states if r['status']=='accepted'}
                fsview[n,design,m]=fixed
                valid=[];errlist=[]
                for p in PAIRS:
                    both=all((tag,m,'F0',p,b) in cg for b in ('H','L'))
                    if both:
                        ep=(change(cg,(tag,m,'F0'),[p],SHORT)-aa[p-1:p])
                        valid.append(p);errlist.append(ep)
                        if m!='P0' or (n==16 and design=='one'):
                            details(m,p,'F0',ep[0],tag)
                    foldout.append([n,design,m,p,fixed.get(p),int(both),*(score(ep) if both else [None]*3)])
                aggregated=score(np.concatenate(errlist,axis=0)) if errlist else [None]*3
                sr=float(np.mean(list(fixed.values())))
                rr[n,design,m]=[sr,*aggregated]
                summary.append([n,design,m,len(fixed),sr,len(valid),*aggregated])
    dump_csv(out,'branch_and_contrast_errors.csv',['comparison','model','preparation','stream','history','observable','RMSE_nm','mean_signed_error_nm'],detail)
    dump_csv(out,'retrained_by_fold.csv',['n_train','design','model','heldout_preparation','static_MSE','complete_dual_branch',*COL],foldout)
    dump_csv(out,'retrained_pooled.csv',['n_train','design','model','accepted_static_folds','static_MSE','complete_forward_folds',*COL],summary)
    other=[];gains={}
    for n in [16,48]:
        for m in ('P0','P19','Tiny56'):
            one,four=(fsview[n,ds,m] for ds in ('one','four'));shared=sorted(set(one)&set(four))
            other.append([n,m,' '.join(map(str,shared)),np.mean([one[p] for p in shared]),np.mean([four[p] for p in shared])])
        o=np.array(rr[n,'one','Tiny56']);f=np.array(rr[n,'four','Tiny56'])
        gains[str(n)]=(100*(1-f/o)).tolist()
    dump_csv(out,'matched_static_plot.csv',['n_train','model','shared_preparations','one_static_MSE','four_static_MSE'],other)
    stops=rows('forward_status.csv')
    failures=Counter(r['reason'] for r in stops if r['model']=='P19' and r['mode']=='learning' and r['branch']=='hold')
    assert failures=={'coefficient_cap_rejected':1,'stretch':11,'bend':8},failures
    r = next(r for r in rows('first_trigger.csv') if r['mode']=='historical' and r['model']=='P19' and r['branch']=='hold')
    assert r['node_ids_1based']=='74-75' and float(r['reached_ps'])==6.049
    info=dict(tiny_percent_rmse_reductions_after_spreading_labels=dict(metric_order=['static_force_MSE','branchwise_central_RMSE','central_history_contrast_RMSE','endpoint_history_contrast_RMSE'],by_frame_budget=gains),P19_first_branch_refit_outcomes=dict(failures),fixed_P19=dict(time_ps=float(r['reached_ps']),nodes=r['node_ids_1based'],extension_percent=100*float(r['extreme_signed'])))
    (out/'validation.json').write_text(json.dumps(info,indent=2)+'\n',encoding='utf-8')
    expected={'hold_start':[.02765,.04227,.04710],'diagonal_archive':[.03791,.03254,.03031],'coupled_spd':[.03722,.03211,.03044],'P0':[.02810,.03625,.04755],'Tiny56':[.03078,.03927,.04845]}
    for k,v in expected.items(): np.testing.assert_allclose(table[k],v,atol=.000005,rtol=0)
    np.testing.assert_allclose(mode[-1][-1],94.29,rtol=0,atol=.005)
    np.testing.assert_allclose(gains['48'][:3],[1.89,8.61,4.16],rtol=0,atol=.005)
    print('Verified Table 2, fixed common-mode fraction, 48-frame reductions and P19 stop counts.')
    print('Output directory:',out)

if __name__=='__main__':
    a=argparse.ArgumentParser(description=__doc__)
    a.add_argument('--out',type=Path,default=HERE/'computed',help='Directory for output tables (default: scores/computed)')
    main(a.parse_args().out)


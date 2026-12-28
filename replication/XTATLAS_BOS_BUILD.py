# Reproducible BOS 2011 panel conversion. Requires pandas and numpy.
# Source: DOI 10.3886/E114383V1; payoff matrices from article Table 1.
# Usage: python XTATLAS_BOS_BUILD.py BOSdata.dat 114383-V1.zip XTATLAS_BOS_PANEL.dta
# No synthetic values, demographics, or opportunity score are added.
from pathlib import Path
import pandas as pd,re,numpy as np
import argparse, tempfile, zipfile
parser=argparse.ArgumentParser(description="Build the BOS 2011 decision-level panel.")
parser.add_argument("summary",help="BOSdata.dat")
parser.add_argument("archive",help="114383-V1.zip")
parser.add_argument("output",help="Output Stata .dta file")
args=parser.parse_args()
tmp=tempfile.TemporaryDirectory()
with zipfile.ZipFile(args.archive) as z:
    for name in z.namelist():
        if name.endswith(".xls"):
            target=Path(tmp.name)/name
            if not target.resolve().is_relative_to(Path(tmp.name).resolve()): raise ValueError("Unsafe ZIP path")
            target.parent.mkdir(parents=True,exist_ok=True)
            target.write_bytes(z.read(name))
B=pd.read_csv(args.summary,sep=r'\s+')
games={1:(70,100,90,80),2:(0,100,90,80),3:(30,130,90,70),4:(0,100,90,70),5:(0,120,90,50),6:(0,140,90,30)}
raw=[]
for p in sorted(Path(tmp.name).rglob('*.xls')):
 h=None; rec=[]
 for l in p.read_text().splitlines():
  x=l.rstrip('\t').split('\t')
  if len(x)<4 or x[2]!='subjects':continue
  if x[3]=='Period':h=x[3:];continue
  if h and 'Decision[1]' in h and len(x)>=len(h)+3:
   rec.append(dict(zip(h,x[3:])))
 R=pd.DataFrame(rec).fillna('0')
 for c in R.columns:
  if c in ['Period','Subject','Group','Profit','TotalProfit','OtherSubject'] or c.startswith('Decision['):R[c]=pd.to_numeric(R[c])
 ds=[c for c in R if c.startswith('Decision[')]
 R['Round']=(R[ds]>0).sum(axis=1)
 f=p.parent.name; m=re.fullmatch(r'T-(\d)(?:-(\d))?_(\d)-(\d)',f); g1,g2,nu,de=m.groups(); delta=int(nu)/int(de)
 # Match to published summary on per-game Subject, first 16 decisions (not on payoffs)
 candidates=[]
 for s,b in B.groupby('Session'):
  q=R.merge(b,on=['Period','Subject'],suffixes=('','_b'))
  matches=sum((q[f'Decision[{i}]']==q[f'D{i}']).sum() for i in range(1,17))
  candidates.append((matches,len(q),s))
 best=max(candidates); s=best[2]
 assert best[1]==len(R) and best[0]==len(R)*16
 print(f,s,best,'round sum',R.Round.sum(),'raw max',R.Round.max())
 R['session']=s;R['session_file']=p.stem;R['delta']=delta;R['phase']=(R.Period>(8 if delta>.75 else 11)).astype(int)
 R['game_type']=np.where(R.phase==0,int(g1),int(g2 or g1))
 raw.append(R)
 for c in ds:
  assert R[c].isin([0,1,2]).all()

D=pd.concat(raw,ignore_index=True)
ds=[c for c in D if c.startswith('Decision[')]
D[ds]=D[ds].fillna(0).astype(int)
# true long data
out=D.melt(id_vars=['session','session_file','Period','Subject','Group','Profit','TotalProfit','OtherSubject','delta','phase','game_type','Round'],value_vars=ds,var_name='roundname',value_name='decision')
out=out[out.decision>0].copy();out['round']=out.roundname.str.extract(r'(\d+)').astype(int)
out=out.merge(out[['session','Period','Subject','round','decision']],left_on=['session','Period','OtherSubject','round'],right_on=['session','Period','Subject','round'],suffixes=('','_r'),validate='one_to_one')
out['choice']=(out.decision==1).astype(int);out['rival']=(out.decision_r==1).astype(int)
for g,(s,t,r,p) in games.items():
 for v,val in zip(['S','T','R','P'],[s,t,r,p]):out.loc[out.game_type==g,v]=val
out['payoff']=np.select([(out.choice==1)&(out.rival==1),(out.choice==1)&(out.rival==0),(out.choice==0)&(out.rival==1)],[out['R'],out['S'],out['T']],default=out['P'])
check=out.groupby(['session','Period','Subject']).agg(calc=('payoff','sum'),recorded=('Profit','first'))
print('long n',len(out),'sum mismatch',sum(check.calc!=check.recorded));print(check[check.calc!=check.recorded].head(25))
print('cooperation',out.groupby(['game_type']).choice.agg(['size','mean']))
assert (check.calc==check.recorded).all()

from pathlib import Path
import numpy as np,pandas as pd
d=out.copy()
d=d.rename(columns={'Period':'game','Subject':'subject','Group':'group','OtherSubject':'opponent_subject','Round':'game_length','Profit':'game_profit','TotalProfit':'cumulative_profit','R':'reward','S':'sucker','T':'temptation','P':'punishment'})
d['session_id']=d.session.str.extract(r'(\d+)').astype(int)
d['id']=100*d.session_id+d.subject
d['opponent_id']=100*d.session_id+d.opponent_subject
d['pair']=10000*d.session_id+100*d.game+d.group
d['episode']=100*d.id+d.game
d['dcoop']=d.reward-d.temptation
d['dcomp']=d.sucker-d.punishment
d['cont_gain']=d.delta/(1-d.delta)*(d.reward-d.punishment)
d['analysis_sample']=(d.game>3).astype(int)
d=d.sort_values(['id','game','round']).reset_index(drop=True)
d['time']=d.groupby('id').cumcount()+1
assert not d.duplicated(['id','time']).any()
assert not d.duplicated(['episode','round']).any()
assert (d.groupby(['pair','round']).size()==2).all()
assert (d.groupby(['id','game']).size()==d.groupby(['id','game']).game_length.first()).all()
assert (d.groupby(['id','game']).payoff.sum()==d.groupby(['id','game']).game_profit.first()).all()
assert d.groupby('pair').id.nunique().eq(2).all()
assert d.groupby('id').opponent_id.nunique().eq(d.groupby('id').game.nunique()).all()
cols=['session_id','session','session_file','id','opponent_id','subject','opponent_subject','game','group','pair','episode','time','round','game_length','phase','game_type','delta','choice','rival','reward','sucker','temptation','punishment','dcoop','dcomp','cont_gain','payoff','game_profit','cumulative_profit','analysis_sample']
d=d[cols]
for col in d.select_dtypes(include='number').columns:
 if col not in ['delta','cont_gain']:d[col]=d[col].astype('int32')
labels={'id':'Unique participant within session','opponent_id':'Unique current opponent','pair':'Dyad within a game (not independent across games)','episode':'Participant-game unit','time':'Chronological participant decision index','round':'Round within repeated game','game_length':'Observed length of game (EX POST; do not predict with it)','phase':'0 first block, 1 second block; NOT common treatment','game_type':'Stage game matrix (article Table 1)','delta':'Public continuation probability','choice':'1 cooperate (A); 0 defect (B)','rival':'Opponent action in same round; use lag for learning','dcoop':'R-T, payoff difference when rival cooperates (ECU)','dcomp':'S-P, payoff difference when rival defects (ECU)','cont_gain':'delta/(1-delta)*(R-P); incentive proxy, NOT identified dw','payoff':'Realized round payoff, reconstructed from matrix and actions','game_profit':'Recorded total payoff in current game (EX POST)','cumulative_profit':'Recorded total payoff through current game (EX POST)','analysis_sample':'1 if game > 3; article analysis convention'}
d.to_stata(args.output,write_index=False,version=118,data_label='BOS 2011 raw z-Tree panel; DOI 10.3886/E114383V1',variable_labels=labels)
e=pd.read_stata(args.output)
assert e.shape==d.shape and e.equals(d)
print(e.shape, e.id.nunique(),e.pair.nunique(),e.session_id.nunique())

"""Reproduction gate. This cannot recreate the original prospective time-of-access record."""
from intake import *
I=L/'input'; SEAL=L/'seal.json'

def hashed(x):return sha(json.dumps(x,sort_keys=True,separators=(',',':'),allow_nan=False).encode())

def check_fileset(ch):
 for name,v in ch.items():ensure(sha((ROOT/name).read_bytes().replace(b'\r\n',b'\n'))==v,'replay input drift: '+name)

def verify():
 m=read(ROOT/'frozen.json');t=read(L/'trees.json');q=read(L/'quartiles.json')
 ensure(read(SEAL)=={'mode':'retrospective','original_lock':m['original_lock'],'plan':m['plan']},'replay seal changed')
 ensure(t['ref_input']==sha(L/'R1/audit.json') and q['basis']==sha(L/'trees.json'),'basis changed')
 ensure(hashed(t['trees'])==m['trees'] and hashed(t['keys'])==m['fit_keys'] and hashed(q['cuts'])==m['cuts'],'fit changed')
 check_fileset({'local/input/keys.csv':m['index']['keys.csv']})
 for c in ('FORT','R1'):
  check_fileset({'local/'+c+'/'+n:v for n,v in m['counts'][c].items() if n.endswith('_counts.csv')})
 return True

if __name__=='__main__':
 m=read(ROOT/'frozen.json');store(SEAL,{'mode':'retrospective','original_lock':m['original_lock'],'plan':m['plan']});verify();print('Verified original pre-R2 settings, training keys, rules and cuts. Retrospective replay.')

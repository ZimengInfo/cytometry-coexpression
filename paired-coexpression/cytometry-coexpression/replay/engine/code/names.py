"""Author workflow paths. No endpoint counts read by this module."""
from intake import *
import h5py,flowio
from collections import Counter,defaultdict
from google.protobuf import descriptor_pb2,descriptor_pool,message_factory
pool=descriptor_pool.DescriptorPool();pool.Add(descriptor_pb2.FileDescriptorSet.FromString((L/'gs_descriptor.bin').read_bytes()).file[0]);
AXES=dict(CD45='KrO-A',CD3='AA750-A',CD4='APC-A',CD8='AF700-A',CD45RA='FITC-A',CCR7='PE-A',CD57='PB-A',CD27='PC7-A',CD28='ECD-A',PD1='PC5.5-A')
ENDS=[(p,*ab) for p in PARENTS for ab in MARKERS]
def pop(p):return f'{CD3}/{p}+'
def quad(p,a,b):return [pop(p)+f'/{p}+ {a}{s} {b}{t}' for s,t in SIGNS]
def gate_list():return [CD3]+[pop(p) for p in PARENTS]+[n for e in ENDS for n in quad(*e)]
def validate_paths(paths):
 c=Counter(paths);return tuple(all(c[n]==1 for n in [CD3,pop(e[0])]+quad(*e)) for e in ENDS)
def key(s,g):
 pat=r'(FORT|R1|R2)_(d\d{3})_(s\d{3})_comp-manual_'+g+r'_none_Inf_(navios|lx)_12-panel\.fcs';m=re.fullmatch(pat,s);ensure(m,'invalid author export name');return m.groups()
def names_only(b):
 c=next(csv.reader(io.TextIOWrapper(io.BytesIO(b),encoding='utf-8-sig')));ensure(all(c.count(f)==1 for f in ('sample','pop','count')),'CSV header');return pd.read_csv(io.BytesIO(b),usecols=['sample','pop'],dtype=str,keep_default_na=False)[['sample','pop']]
def parse_pb(raw,t='GatingHierarchy'):
 b=io.BytesIO(raw);sz=0
 for v in range(5):
  z=b.read(1);ensure(z,'truncated varint');k=z[0];sz|=(k&127)<<(7*v)
  if k<128:break
 x=b.read();ensure(len(x)==sz,'bad protobuf size');return message_factory.GetMessageClass(pool.FindMessageTypeByName('pb.'+t)).FromString(x)
def rects(g):
 ensure(not g.trans.tp and not g.comp.spillOver,'gate transformed scale unknown');nodes=g.tree.node;ensure(nodes[0].node.thisName=='root','root');paths=[''];mapping={}
 for i,x in enumerate(nodes[1:],1):
  ensure(x.parent<i,'non-tree');n=paths[x.parent]+'/'+x.node.thisName;paths.append(n);ensure(n not in mapping,'duplicate node');mapping[n]=x.node.thisGate
 ensure(all(validate_paths(paths)),'incomplete path');res={}
 for n in gate_list()[1:]:
  r=mapping[n];v=r.pg.param;ensure(r.type==5 and r.isTransformed and not r.isGained and not r.neg and len(v.params)==len(v.vertices)==2,'gate geometry')
  expected=['CD4','CD8'] if n in map(pop,PARENTS) else [s[:-1] for s in n.split('/')[-1].split()[1:]]
  ensure(list(v.params)==[AXES[x] for x in expected],'gate axis order');lo,hi=v.vertices;ensure(lo.x<=hi.x and lo.y<=hi.y,'vertices');res[n]=(tuple(expected),(lo.x,lo.y),(hi.x,hi.y))
 for e in ENDS:
  quads=[res[n] for n in quad(*e)];cuts=quads[0][1];ensure(all(map(np.isfinite,cuts)),'cut')
  for (_,lo,hi),ss in zip(quads,SIGNS):
   for j,s in enumerate(ss):ensure((lo[j],hi[j])==((cuts[j],np.inf) if s=='+' else (-np.inf,cuts[j])),'inconsistent signs or quadrant edges')
 return res
def header(b):
 ensure(b[:6]==b'FCS3.0','unsupported file');f=flowio.FlowData(io.BytesIO(b),only_text=True);t=f.text;h=f.header;ensure(f.events is None and f.channel_count in (14,16) and t['nextdata']=='0' and t['datatype']=='F' and t['mode']=='L' and t['byteord'] in ('4,3,2,1','1,2,3,4'),'FCS profile')
 ensure(all(t[f'p{i}b']=='32' for i in f.channels) and h['data_stop']-h['data_start']+1==f.event_count*f.channel_count*4 and h['data_stop']<len(b) and h['text_stop']<h['data_start'] and (int(t['begindata']),int(t['enddata']))==(h['data_start'],h['data_stop']),'FCS bounds')
 channels={v['pnn']:v for v in f.channels.values()};expected=set(AXES.values())|{'FSC-A','FSC-W','SSC-A','TIME'}|({'FSC-H','SSC-H'} if f.channel_count==16 else set());ensure(set(channels)==expected and len(channels)==f.channel_count,'unexpected or duplicated channel');ensure(all(channels[v]['pns']==k+'-'+v and channels[v]['pne']==(0,0) and channels[v]['png']==1.0 for k,v in AXES.items()),'marker mismatch');return (t.get('transformation'),t.get('cyt',''),t.get('byteord'),tuple(channels))
def gkey(n):
 r=n.split('/');coh,group,inst,sid=r[1:5];ensure(group==('gatingsets.panel.manualcomp' if coh=='FORT' else 'gatingsets.compensation.panel.manualcomp'),'wrong group')
 raw=r[-2].removesuffix('.flowWorkspace_gatingset');ensure(('_raw_' if coh!='FORT' else '_comp-manual_') in raw,'gate source');k=key(raw.replace('_raw_','_comp-manual_')+'.fcs','ungated');ensure((coh,sid,inst)==(k[0],k[2],k[3]),'gs mismatch');return k
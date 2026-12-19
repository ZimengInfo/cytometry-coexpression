from evidence import qc,inventory,ensure,Path,sys,verify
if __name__=='__main__':
 verify();out=Path(sys.argv[1]);out.mkdir();q=qc();v=inventory()
 ensure(len(q)==224 and len(v)==105,'QC dimensions')
 for first,N,P in [('first',219,2628),('repeat_QC_only',101,1212)]:
  z=q[q.visit==first];spec=int(z.loc[(z.row_type=='CD3') & (z.instrument=='navios'),'checked'].sum());plots=int(z.loc[z.row_type=='plot','checked'].sum());ensure((spec,plots)==(N,P),'visit / plot denominator');print(first,spec,plots)
 for name,data in [('inventory',v),('gate_and_join_QC',q)]:data.to_csv(out/(name+'.csv'),index=False,lineterminator='\n',float_format='%.15g',na_rep='',mode='x')

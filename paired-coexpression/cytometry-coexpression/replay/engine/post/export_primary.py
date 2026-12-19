from results import aggregate, validate, Path, sys
if __name__=='__main__':
 out=Path(sys.argv[1]);tables=aggregate();validate(tables)
 for name,data in tables.items():
  data.to_csv(out/(name+'.csv'),index=False,lineterminator='\n',float_format='%.15g',na_rep='',mode='x');print(name,len(data))

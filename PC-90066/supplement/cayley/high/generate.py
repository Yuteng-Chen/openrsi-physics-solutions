import sys,json
sys.path.insert(0,'..')
import build
def high():
    data=json.load(open('../normal/all.json'))
    for g in build.groups():
        X,b,q,ind,C=build.power_data(g)
        if len(q)>18:
            A,f=build.table(C,list(range(len(q))))
            data.append(['Ab_'+build.label(g),A,f])
    tables={}
    for name,A,f in data:
        if len(f)<=18:continue
        h=str((A,f))
        if h not in tables:tables[h]=[name,A,f,[]]
        tables[h][-1].append(name)
    return sorted(tables.values(),key=lambda x:-len(x[2]))
if __name__=='__main__':
    data=high()
    json.dump({k:g for k,A,f,g in data},open('families.json','w'))
    print('Control 112 3 1 90 21 1 30 81 1 2 -3 1 -10 9')
    for name,A,f,g in data:print(name,sum(f),len(f),*f,*sum(A,[]))

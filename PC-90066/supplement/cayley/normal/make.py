import json,collections
def unique():
    d={}
    for l,A,f in json.load(open('all.json')):
        if len(f)>18:continue
        key=str([A,f])
        if key not in d:d[key]=[l,A,f,[]]
        d[key][-1].append(l)
    return sorted(d.values(),key=lambda t:-len(t[2]))
def generate():
    yield 'Control',[[1,30,81],[1,2,-3],[1,-10,9]],[1,90,21]
    for name,A,f,labels in unique():yield name,A,f
if __name__=='__main__':
    for name,A,f in generate():print(name,sum(f),len(f),*f,*sum(A,[]))
    json.dump({l:labs for l,A,f,labs in unique()},open('aliases.json','w'))

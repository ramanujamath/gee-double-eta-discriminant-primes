import re, html, sys
def page_lines(path):
    s=open(path).read()
    out=[]
    for pi,pg in enumerate(s.split('<page ')[1:],start=1):
        words=[(float(a),float(b),float(c),float(d),html.unescape(t)) for a,b,c,d,t in
               re.findall(r'<word xMin="([\d.]+)" yMin="([\d.]+)" xMax="([\d.]+)" yMax="([\d.]+)">(.*?)</word>',pg)]
        normal=[w for w in words if w[3]-w[1]>6]
        sup=[w for w in words if w[3]-w[1]<=6]
        # group normal into lines by yMax
        normal.sort(key=lambda w:(round(w[3]),w[0]))
        lines=[]
        for w in normal:
            if lines and abs(lines[-1][0]-w[3])<1.5: lines[-1][1].append(w)
            else: lines.append([w[3],[w]])
        # attach superscripts: to word whose xMax ~ sup xMin and baseline within 4
        res=[]
        for y,ws in lines:
            ws.sort(key=lambda w:w[0])
            toks=[[w[0],w[2],w[4]] for w in ws]
            res.append([y,toks])
        for sw in sup:
            best=None
            for y,toks in res:
                if 0<=y-sw[3]<=6:
                    for t in toks:
                        if abs(t[1]-sw[0])<0.8:
                            best=t
            if best is not None:
                best[2]+='^'+sw[4]; best[1]=sw[2]
            else:
                res.append([sw[3],[[sw[0],sw[2],'^^'+sw[4]]]])
        res.sort(key=lambda r:r[0])
        out.append((pi,[' '.join(t[2] for t in sorted(toks)) for y,toks in res if y<790]))
    return out
if __name__=='__main__':
    for pi,ls in page_lines(sys.argv[1]):
        if pi in map(int,sys.argv[2:]):
            print('=== page',pi); print('\n'.join(ls))

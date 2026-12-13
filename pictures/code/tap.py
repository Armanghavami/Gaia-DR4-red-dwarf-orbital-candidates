import requests, time, sys, io
B='https://gea.esac.esa.int/tap-server/tap'
def sync(q, fmt='csv'):
    r=requests.post(B+'/sync',data=dict(REQUEST='doQuery',LANG='ADQL',FORMAT=fmt,QUERY=q),timeout=600); r.raise_for_status(); return r.text
def asyncq(q, out, poll=10, maxwait=3600):
    r=requests.post(B+'/async',data=dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',PHASE='RUN',MAXREC=3000000,QUERY=q),allow_redirects=False,timeout=120)
    loc=r.headers['Location']; t0=time.time()
    while True:
        ph=requests.get(loc+'/phase',timeout=60).text.strip()
        if ph in ('COMPLETED','ERROR','ABORTED'): break
        if time.time()-t0>maxwait: raise SystemExit('timeout')
        time.sleep(poll)
    if ph!='COMPLETED': print(requests.get(loc,timeout=60).text[:2000]); raise SystemExit(ph)
    with requests.get(loc+'/results/result',stream=True,timeout=600) as g:
        with open(out,'wb') as f:
            for ch in g.iter_content(1<<20): f.write(ch)
    print('done',out,round(time.time()-t0),'s')
if __name__=='__main__':
    asyncq(open(sys.argv[1]).read(), sys.argv[2])

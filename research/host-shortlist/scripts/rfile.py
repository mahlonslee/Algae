import requests, io, os
S=requests.Session(); S.verify=os.path.expanduser('~/.ccr/ca-bundle.crt')
B="https://sra-pub-metadata-us-east-1.s3.amazonaws.com/"
class RF(io.RawIOBase):
    def __init__(s,key):
        s.url=B+key; s.pos=0
        s.size=int(S.head(s.url).headers['Content-Length'])
        s.cache={}
    def readable(s): return True
    def seekable(s): return True
    def tell(s): return s.pos
    def seek(s,o,w=0):
        s.pos = o if w==0 else (s.pos+o if w==1 else s.size+o); return s.pos
    def read(s,n=-1):
        if n<0: n=s.size-s.pos
        if n==0 or s.pos>=s.size: return b''
        end=min(s.size,s.pos+n)-1
        for i in range(5):
            try:
                r=S.get(s.url,headers={'Range':f'bytes={s.pos}-{end}'},timeout=300); r.raise_for_status(); d=r.content; break
            except Exception as e:
                if i==4: raise
        s.pos+=len(d); return d
    def readinto(s,b):
        d=s.read(len(b)); b[:len(d)]=d; return len(d)
def listkeys(prefix):
    import re
    keys=[];tok=None
    while True:
        u=B+f"?list-type=2&prefix={prefix}"+(f"&continuation-token={requests.utils.quote(tok)}" if tok else "")
        t=S.get(u).text
        keys+=re.findall(r'<Key>(.*?)</Key>',t)
        m=re.search(r'<NextContinuationToken>(.*?)<',t)
        if not m: return keys
        tok=m.group(1)

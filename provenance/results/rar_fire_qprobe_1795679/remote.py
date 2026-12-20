"""Read only the required ranges of public FIRE-2 Core snapshots on a compute node."""
import hashlib
import io
from pathlib import Path
import re
import requests
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry

BASE='https://users.flatironinstitute.org/~mgrudic/fire2_public_release/core/'
RUNS=('m11i_res7100','m11e_res7100','m11h_res7100','m11d_res7100','m11b_res2100')


class Remote(io.RawIOBase):
    block = 1024**2

    def __init__(self,url,ledger,limit):
        assert url.startswith(BASE)
        self.url,self.ledger,self.limit=url,ledger,limit
        self.pos=0
        self.size=self.etag=None
        self.cache={}
        self.client=requests.Session()
        self.client.mount('https://',HTTPAdapter(max_retries=Retry(total=3,backoff_factor=1,
            status_forcelist=[429,500,502,503,504])))
        self.get(0)

    def get(self,index):
        if index in self.cache:
            return self.cache[index]
        start=index*self.block
        end=start+self.block-1
        if self.size is not None:
            end=min(end,self.size-1)
        assert 0<=start<=end and (len(self.cache)+1)*self.block<=self.limit
        headers={'Range':f'bytes={start}-{end}','Accept-Encoding':'identity'}
        if self.etag:
            headers['If-Match']=self.etag
        with self.client.get(self.url,headers=headers,timeout=(15,50),stream=True,allow_redirects=False) as r:
            assert r.status_code==206, (self.url,r.status_code)
            lo,hi,n=map(int,re.fullmatch(r'bytes (\d+)-(\d+)/(\d+)',r.headers['Content-Range']).groups())
            if self.size is None:
                self.size=n
                self.etag=r.headers['ETag']
            assert n==self.size and r.headers['ETag']==self.etag and (lo,hi)==(start,min(end,n-1))
            data=r.content
            assert len(data)==hi-lo+1
        self.cache[index]=data
        self.ledger.write(f'{self.url}\t{self.etag}\t{n}\t{lo}\t{hi}\t{hashlib.sha256(data).hexdigest()}\n')
        self.ledger.flush()
        return data

    def seek(self,offset,whence=0):
        self.pos=[0,self.pos,self.size][whence]+offset
        assert self.pos>=0
        return self.pos

    def tell(self):
        return self.pos

    def readinto(self,b):
        n=min(len(b),max(0,self.size-self.pos))
        p=0
        while p<n:
            i,j=divmod(self.pos,self.block)
            take=min(self.block-j,n-p)
            b[p:p+take]=self.get(i)[j:j+take]
            p+=take
            self.pos+=take
        return p

    def close(self):
        self.client.close()
        self.cache.clear()
        super().close()

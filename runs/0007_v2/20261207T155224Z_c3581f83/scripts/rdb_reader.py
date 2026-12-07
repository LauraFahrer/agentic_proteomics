import sys,zlib,struct,rdata,bz2,lzma,gzip
def dec(b):
    n=struct.unpack('>I',b[:4])[0]; body=b[4:]
    t=body[:1]
    if t==b'Z': r=lzma.LZMADecompressor(format=lzma.FORMAT_RAW,filters=[{'id':lzma.FILTER_LZMA2,'preset':9|lzma.PRESET_EXTREME}]).decompress(body[1:])
    elif t==b'2': r=bz2.decompress(body[1:])
    elif t==b'0': r=body[1:]
    else: r=zlib.decompress(body)
    assert len(r)==n,(len(r),n,t)
    return r
def load_lazy(base):
    idx=rdata.conversion.convert(rdata.parser.parse_data(gzip.decompress(open(base+'.rdx','rb').read())))
    rdb=open(base+'.rdb','rb').read(); out={}
    for name,(off,ln) in idx['variables'].items():
        out[name]=rdata.conversion.convert(rdata.parser.parse_data(dec(rdb[int(off):int(off)+int(ln)])))
    return out

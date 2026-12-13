"""Reconstruct public queries. Default is strictly offline. Never overwrite the freeze."""
import argparse,csv,hashlib,math,re,time
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
from threading import Lock
from urllib.parse import urlencode, urlsplit
from urllib.request import Request,urlopen
ROOT=Path(__file__).resolve().parent
RAW=ROOT/'raw'
def screen(directory=RAW):
    stars={}
    with (directory/'kois.csv').open() as f:
        for k,_,*fields in list(csv.reader(f))[1:]:
            p,t,d,h,score,co,ec,x,y,s,m,r,b=[float(v or 0) for v in fields]
            if 5<s<18 and not ec and .6<p<25 and .15<d/p<4 and m<16 and h>450:
                stars[k]=(p,h,m,r+x/3600/math.cos(math.radians(b)),b+y/3600)
    return dict(sorted(stars.items()))
def shortlist():
    items=list(screen().items())
    for row in (RAW/'allg').read_text().splitlines():
        fields=row.split('\t')
        if not fields[0].strip().isdigit():continue
        num,sep,src,ra,dec,g,var,*_=fields
        k,(p,h,m,*pos)=items[int(num)-1]
        if float(sep)<1.5 and var.strip()!='VARIABLE' and float(g)<19 and round(h/1e6*10**(.4*(float(g)-m)),3)>.018 and round(p,3)>1.2:
            yield k,src
# Historical batches include other shortlist fields. Keep the original order for
# exact replay of raw/koi and raw/vari_* only. No extra stars enter the fits.
KOI_REPLAY_IDS='11607193,3437776,9307105'
GAIA_REPLAY_IDS='2132642581787012864,2051384922988675456,2132642581787012352,2051384927287444992'

def requests(directory=RAW, batches=True):
    def add(name,url,**params):req[name]=(url+('?'+urlencode(params) if params else ''),None)
    req={}
    nasa='https://exoplanetarchive.ipac.caltech.edu/TAP/sync'
    gaia='https://gea.esac.esa.int/tap-server/tap/sync'
    viz='https://vizier.cfa.harvard.edu/viz-bin/asu-tsv'
    sim='https://simbad.cfa.harvard.edu/simbad/sim-tap/sync'
    add('kois.csv',nasa,query='select kepid,kepoi_name,koi_period,koi_time0bk,koi_duration,koi_depth,koi_score,koi_fpflag_co,koi_fpflag_ec,koi_dikco_mra,koi_dikco_mdec,koi_dikco_msky,koi_kepmag,ra,dec from cumulative where koi_fpflag_co=1',format='csv')
    for name,q in [('cumulative','select * from cumulative where kepid=11607193'),('koi',f'select * from q1_q17_dr25_koi where kepid in ({KOI_REPLAY_IDS})'),('dr25tce','select * from q1_q17_dr25_tce where kepid=11607193')]:
        add(name,nasa,query=q,format='csv')
    n='q1_q17_dr25_sup_koi'
    add(n,'https://exoplanetarchive.ipac.caltech.edu/cgi-bin/nstedAPI/nph-nstedAPI',table=n,where='kepid=11607193',format='csv',select='*')
    add('cert.pdf','https://archive.stsci.edu/missions/kepler/dv_files/0116/011607193/kplr011607193_q1_q17_dr25_obs_tcert.pdf')
    for file in sorted(Path(n) for n in manifest() if n.startswith('kplr')):
        add(file.name,'https://archive.stsci.edu/missions/kepler/target_pixel_files/0116/011607193/'+file.name)
    for sector in [14,15,40,41,53,54,55,74,75]:
        add(f's{sector}.zip','https://mast.stsci.edu/tesscut/api/v0.1/astrocut',ra=289.875634,dec=49.68667,x=7,y=7,units='px',sector=sector)
    add('11607193.wide','https://irsa.ipac.caltech.edu/cgi-bin/ZTF/nph_light_curves',POS='CIRCLE 289.8756483 49.6867239 0.003',FORMAT='csv')
    for k in ('11607193','11607199'):add(k+'.keb','https://keplerebs.villanova.edu/overview/',k=k)
    for name,source,n in [('abd','J/AJ/151/101',2000),('cough','J/AJ/147/119',4000),('keb','J/AJ/151/68',4000)]:
        add(name,viz,**{'-source':source,'-out.max':n})
    for name,source in [('applied','II/362/stars,II/366/catv2021,J/ApJS/258/16/tess-ebs,I/358/veb,B/vsx/vsx,IV/39/tic82,V/133/kic'),('zcat','II/363,J/ApJS/249/18,II/367,II/349,II/340,J/ApJS/254/11,J/ApJS/258/16')]:
        add(name,viz,**{'-source':source,'-c':'289.8756342 +49.6866699','-c.rs':10,'-out.add':'_r'})
    if batches:
        coords='\n'.join(f'{v[-2]:.7f} +{v[-1]:.7f}' for v in screen(directory).values())
        for name,source,key in [('allg','I/355/gaiadr3','Source,RA_ICRS,DE_ICRS,Gmag,VarFlag,RUWE,Plx,BP-RP'),('allv','B/vsx/vsx','Name,Type,Period')]:
            body=f'-source={source}\n-out={key}\n-c.rs=4\n-out.max=5000\n-out.add=_r,_q\n-c=<<====\n{coords}\n===='
            req[name]=(viz,body.encode())
    for name,q in [('sim','select main_id,otype,ra,dec,nbref,ids from basic left join ids on oid=oidref'),('simrefs','select main_id, bibcode,title from basic join has_ref on oid=oidref join ref on oidbib=oidbibref')]:
        add(name,sim,request='doQuery',lang='ADQL',format='csv',query=q+" where 1=contains(point('ICRS',ra,dec),circle('ICRS',289.8756342,49.6866699,0.005))")
    def tap(n,u,q):add(n,u,REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=q)
    tap('nedcone','https://ned.ipac.caltech.edu/tap/sync',"select top 20 * from NEDTAP.objdir where 1=contains(point('ICRS',ra,dec),circle('ICRS',289.8756342,49.6866699,0.003))")
    for name,dr,pt in [('11607193.dr4',4,'289.8756483,49.6867239'),('dr3',3,'289.8756342,49.6866699')]:
        tap(name,gaia,f"select * from gaiadr{dr}.gaia_source where 1=contains(point('ICRS',ra,dec),circle('ICRS',{pt},0.004))")
    for n in ['vari_eclipsing_binary','vari_classifier_result']:
        tap(n,gaia,f"select * from gaiadr4.{n} where source_id in ({GAIA_REPLAY_IDS})")
    for n,q in [('arxiv','all:"11607199" OR all:"2132642581787012864" OR all:"KOI-983.02" OR all:"11607193"'),('arxiv2','all:"267671067" OR all:"19193015+4941121" OR all:"KOI-983" OR all:"267671065"')]:
        add(n,'https://export.arxiv.org/api/query',search_query=q,max_results=30)
    return req

def manifest():
    expected={Path(n).name:h for h,n in (row.split() for row in (ROOT/'EXTERNAL_DATA_SHA256SUMS.txt').read_text().splitlines())}
    if len(expected)!=52:raise ValueError("manifest")
    return expected

def verify():
    expected=manifest()
    if set(expected)!={f.name for f in RAW.iterdir()} or len(expected)!=52:raise ValueError('inventory')
    for name,sha in expected.items():
        if hashlib.sha256((RAW/name).read_bytes()).hexdigest()!=sha:raise ValueError(name)
    if set(expected)!=set(requests()):raise ValueError('query coverage')
    return expected

# Volatile archive metadata for the original retrieval. No photometry is
# stored here. Every reconstructed file must match its full original SHA-256.
VIZIER_DATES = {
    'abd': b'2026-12-13T18:02:49',
    'allg': b'2026-12-13T18:00:01',
    'allv': b'2026-12-13T18:01:21',
    'applied': b'2026-12-13T18:06:24',
    'cough': b'2026-12-13T18:05:17',
    'keb': b'2026-12-13T18:05:19',
    'zcat': b'2026-12-13T18:09:28',
}
# Row fingerprints specify order while preserving duplicate rows.
ROW_ORDER = {
    '11607193.dr4': ['75205d4558dfafc3', '9323d1cae11b5949', '2c461874d0f24905', '96b9ba3bc430fb37'],
    'dr3': ['02a3b08fed6681b8', 'c100da10fbdb0954', '72a93cf7544ff19d', 'b41180b244f97df5'],
    'simrefs': ['4bebd55b67db52a7', '47e972681e2a7ce5', 'd514415b78de9fc4', '3fcee97f1396440c', '2ed4286cbe329ad1', 'b8c02a7271501da1', '580ddd9d4ac07072', '32de01b703779807', '8c8e0a7c8ecc4968', '2656993fc0e7b537', '62130180cdd4dc08', '639ae230b82dfbda', 'd9efe775df868286', '01ce71de750daa09', '7195329a5e21da3e', 'd4e9fe092eacd8b2', 'e00f75dc47bdd825', '70226235cde390dc'],
    'koi': ['5de2dd40509de2cf', 'fd16f210e0202a21', '0ef4d30774a4cc1e', 'f025db86cac7f2db', 'd4846051885ea5c0'],
    'cumulative': ['5de2dd40509de2cf', '6c55cc7644885b2f', '34985fff6ea278c3'],
    'dr25tce': ['ed1d6952fb50da5c', '1c2c16e5c95165f9', '9f55951a16553eaf'],
    'vari_classifier_result': ['b34d1d096c6bd6e9', 'd7aee5a631e9ba7d', 'd55b6e31da278542'],
    'vari_eclipsing_binary': ['0471eaeba0448e23'],
    'nedcone': ['9372e6088aab755f', 'f14ea48df0c3389f', 'f27397ea460320f9', 'fbc70f35d9f05e9d', '7a47efc7ec723c92'],
}
# FITS creation stamp, HDU checksum strings, ZIP time fields.
TESS_METADATA = {
    's14.zip': (b'2026-12-13T18:04:15', [b'GOHiHLHgGLHgGLHg', b'UXSJaWRIXWRIaWRI', b'9aGeHRGb9XGbEXGb'], '88908d5d', '1fde1e6b'),
    's15.zip': (b'2026-12-13T18:04:15', [b'KPFfNNFcKNFcKNFc', b'R5SMT5QJR5QJR5QJ', b'9jHbGj9b9jGbGj9b'], '88908d5d', '1fde1e6b'),
    's40.zip': (b'2026-12-13T18:04:17', [b'DNDdGMAdDMAdDMAd', b'UeOqabNnWbNnabNn', b'9c7Q9Z5O9a5O9Y5O'], '89908d5d', '21de1e6b'),
    's41.zip': (b'2026-12-13T18:04:17', [b'BNAiBM8hBMAhBM7h', b'UaFTXaERUaERUaER', b'CgAaFZ4XCd9aCZ9W'], '89908d5d', '21de1e6b'),
    's53.zip': (b'2026-12-13T18:04:18', [b'JNCdKNBbJNBbJNBb', b'aaCFaR9CaXCCaX9C', b'8gBV8f9V8fAV8f9V'], '89908d5d', '22de1e6b'),
    's54.zip': (b'2026-12-13T18:04:19', [b'DIBlEG9jDGAjDG9j', b'5ifH8ffG5ffG5ffG', b'4a7a5U5S4Z5Y4Z5Y'], '8a908d5d', '23de1e6b'),
    's55.zip': (b'2026-12-13T18:04:20', [b'BKAhDI6gBIAgBI5g', b'PfjCQfh9PfhAPfh9', b'7cAW9Z4T7b9T7Z9T'], '8a908d5d', '24de1e6b'),
    's74.zip': (b'2026-12-13T18:08:06', [b'ZDGVeCFSZCFSdCFS', b'gZZUhWZTgWZTgWZT', b'3RBZARAW4RAWARAW'], '03918d5d', '06df1e6b'),
    's75.zip': (b'2026-12-13T18:08:06', [b'ZBJSeAHQZAHQbAHQ', b'4HFJ59CG4GCG49CG', b'4aAa7T9R4ZAX4Z7X'], '03918d5d', '06df1e6b'),
}

def original_bytes(name, data):
    if name in VIZIER_DATES:
        # The Coughlin query crossed a second boundary between headers.
        request_date = b'2026-12-13T18:05:18' if name == 'cough' else VIZIER_DATES[name]
        return re.sub(rb'(?m)^(#    Date: |#INFO\trequest_date=)\d{4}-\d\d-\d\dT\d\d:\d\d:\d\d',
                      lambda m: m[1]+(request_date if m[1].endswith(b'=') else VIZIER_DATES[name]), data)
    if name == 'q1_q17_dr25_sup_koi':
        return re.sub(rb'(?m)^ .{23}(?=   nstedapi)', b' 2026-12-13 10:06:34 PST', data)
    if name in ROW_ORDER:
        def order(row):
            return ROW_ORDER[name].index(hashlib.sha256(row).hexdigest()[:16])
        return b''.join(sorted(data.splitlines(keepends=True), key=order))
    if name in TESS_METADATA:
        return restore_tess(name, data)
    return data

def restore_tess(name, data):
    import io, struct, zipfile, zlib
    date, checksums, dos, epoch = TESS_METADATA[name]
    with zipfile.ZipFile(io.BytesIO(data)) as archive:
        info, = archive.infolist()
        if info.compress_type != zipfile.ZIP_STORED:
            raise ValueError('unexpected ZIP compression')
        payload = archive.read(info)
        directory = archive.start_dir
    start = directory - len(payload)
    # Only restore checksum strings and the dates in checksum comments.
    # The scientific data and the data-unit sums come from the download.
    values = iter(checksums)
    payload = re.sub(rb"CHECKSUM= '[^']{16}'", lambda m: b"CHECKSUM= '"+next(values)+b"'", payload)
    payload = re.sub(rb'checksum updated .{19}', b'checksum updated '+date, payload)
    result = bytearray(data)
    result[start:directory] = payload
    crc = struct.pack('<I', zlib.crc32(payload))
    # Local and central file records have different extended timestamp layouts.
    for offset, first, count in [(10, 30, 2), (directory+12, directory+46, 1)]:
        result[offset:offset+8] = bytes.fromhex(dos) + crc
        ext = first + len(info.filename.encode())
        if result[ext:ext+2] != b'UT':
            raise ValueError('unexpected ZIP timestamp field')
        result[ext+5:ext+5+4*count] = bytes.fromhex(epoch)*count
    return bytes(result)

def restore(replay, expected):
    import tempfile
    if RAW.exists() or RAW.is_symlink():
        raise FileExistsError('raw already exists, refusing to replace it')
    with tempfile.TemporaryDirectory(dir=ROOT) as temp:
        folder = Path(temp)/'raw'
        folder.mkdir()
        for name, digest in expected.items():
            data = (replay/name).read_bytes()
            if hashlib.sha256(data).hexdigest() != digest:
                data = original_bytes(name, data)
                if hashlib.sha256(data).hexdigest() != digest:
                    raise ValueError('changed archive product: '+name)
                report(name, 'original metadata or row order restored')
            (folder/name).write_bytes(data)
        if set(requests(folder)) != set(expected):
            raise ValueError('query coverage')
        folder.rename(RAW)
    print(len(verify()), 'original SHA-256 matches in raw/')


_output_lock = Lock()

def report(*args):
    with _output_lock:
        print(*args, flush=True)

def download(name, request, directory, expected):
    url, body = request
    path = directory / name
    if not path.exists():
        for attempt in range(3):
            try:
                with urlopen(Request(url, data=body), timeout=300) as response:
                    data = response.read()
                if name in VIZIER_DATES and (b'QUERY_STATUS=ERROR' in data or b'no connection' in data):
                    raise ValueError('VizieR service unavailable')
                if name in VIZIER_DATES and data.count(b'#RESOURCE=') < (7 if name in ('applied','zcat') else 1):
                    raise ValueError('incomplete VizieR response')
                if len(data)<25 or (b'<html' in data[:250].lower() and not name.endswith('.keb')):
                    raise ValueError('invalid response')
                break
            except Exception as exc:
                if getattr(exc,'code',None) in (401,403,429) or attempt==2:
                    raise
                time.sleep(4)
        with path.open('xb') as out:
            out.write(data)
    data = path.read_bytes()
    if hashlib.sha256(data).hexdigest() == expected[name]:
        report(name, 'identical')
        return True
    restored = original_bytes(name, data)
    ok = hashlib.sha256(restored).hexdigest() == expected[name]
    report(name, 'verified after metadata or ordering restoration' if ok else 'SHA-256 mismatch')
    return ok

def main():
    parser = argparse.ArgumentParser()
    group = parser.add_mutually_exclusive_group()
    group.add_argument('--verify', action='store_true', help='offline checksum verification (default)')
    group.add_argument('--list', action='store_true', help='print queries using local kois.csv')
    group.add_argument('--fetch', nargs='+', metavar='NAME', help='retrieve names or all into replay/')
    group.add_argument('--restore', action='store_true', help='restore verified original files from replay/ into a new raw/')
    args = parser.parse_args()
    if args.restore:
        restore(ROOT/'replay', manifest())
        return
    if not (args.fetch or args.list):
        print(len(verify()), 'verified,', len(screen()), 'fields, shortlist', list(shortlist()))
        return
    expected = manifest()
    replay = ROOT / 'replay'
    if args.list:
        directory = RAW if (RAW/'kois.csv').exists() else replay
        for name,(url,body) in requests(directory).items():
            print(name,url,body.decode() if body else '')
        return
    names = set(expected) if 'all' in args.fetch else set(args.fetch)
    if set(args.fetch)-set(expected)-{'all'}:
        parser.error('unknown file')
    replay.mkdir(exist_ok=True)
    if replay.is_symlink():
        parser.error('replay must be a real directory')
    queries = requests(batches=False)
    def retrieve(name):
        try:
            return download(name, queries[name], replay, expected)
        except Exception as exc:
            report(name, 'failed:', exc)
            return False
    matched = 0
    if names & {'allg','allv','kois.csv'}:
        names.add('kois.csv')
        matched += retrieve('kois.csv')
        if names & {'allg','allv'}:
            try:
                queries = requests(RAW if (RAW/'kois.csv').exists() else replay)
            except Exception as exc:
                print('Cannot build VizieR batches:', exc)
    # Keep at most one outstanding request per archive host.
    groups = {}
    for name in sorted(names-{'kois.csv'}):
        host = urlsplit(queries.get(name, ('',None))[0]).netloc
        groups.setdefault(host, []).append(name)
    def batch(files):
        return sum(retrieve(name) for name in files)
    with ThreadPoolExecutor(max_workers=6) as pool:
        matched += sum(pool.map(batch, groups.values()))
    print(f'{matched}/{len(names)} original SHA-256 matches including reconstructed files')
    if matched != len(names):
        raise SystemExit(1)
if __name__=='__main__':main()

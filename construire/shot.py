import asyncio,sys,json
from playwright.async_api import async_playwright
# argumente: latime inaltime nume;js ...
async def main():
    w,h=int(sys.argv[1]),int(sys.argv[2]);mob=w<700
    async with async_playwright() as p:
        b=await p.chromium.launch(executable_path='/usr/bin/google-chrome',args=['--use-gl=angle','--use-angle=swiftshader','--enable-unsafe-swiftshader','--no-sandbox','--ignore-gpu-blocklist'])
        c=await b.new_context(viewport={'width':w,'height':h},device_scale_factor=float(__import__("os").environ.get("DSF","1")),reduced_motion='reduce',has_touch=mob)
        await c.route('**/fonts.g*',lambda r:r.abort())
        g=await c.new_page();g.on('console',lambda m:print('CONSOLA',m.type,m.text[:300]) if m.type in('error','warning') and 'ERR_FAILED' not in m.text and 'ReadPixels' not in m.text else None);g.on('pageerror',lambda e:print('EROARE',str(e)[:500]))
        await g.goto('http://127.0.0.1:8123/'+(sys.argv[3] if sys.argv[3][:1]=='#' else ''))
        await g.wait_for_function('window.NeuroAtlas&&NeuroAtlas._.gata()',timeout=60000)
        for a in sys.argv[3:]:
            if a[:1]=='#': a=a[1:]+';0'
            n,js=a.split(';',1);r=await g.evaluate('async()=>{const A=window.NeuroAtlas;const x=await(async()=>{'+('' if js=='0' else js)+'})();await new Promise(r=>setTimeout(r,250));return x}')
            await g.wait_for_function('NeuroAtlas._.gata()',timeout=60000);await g.wait_for_timeout(500)
            if r is not None: print(n,json.dumps(r,ensure_ascii=False)[:600])
            await g.screenshot(path=f'/home/user/w/out/s_{n}.jpg',type='jpeg',quality=80,timeout=60000)
        await b.close()
asyncio.run(main())

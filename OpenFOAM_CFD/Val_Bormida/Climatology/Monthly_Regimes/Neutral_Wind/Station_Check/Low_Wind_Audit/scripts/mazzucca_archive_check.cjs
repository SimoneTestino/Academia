/* Inspect the normal station/year selector of the public regional air dashboard. */
const {webkit} = require('playwright-core');
const fs = require('node:fs/promises');
const assert = require('node:assert/strict');

async function dropdown(frame,label,choose){
  const visual = frame.locator('div.visualContainer').filter({has:frame.getByText(label,{exact:true})}).first();
  const opener = visual.locator('[role="combobox"],.slicer-dropdown-menu').first();
  await opener.click();
  const all=frame.locator('[role=option]:visible');
  await frame.page().waitForTimeout(1000);
  const options = new Set();
  for(let i=0;i<30;i++){
    const labels=(await all.allTextContents()).map(x=>x.trim()).filter(Boolean);
    const previous=options.size;
    for(const name of labels)options.add(name);
    if(choose){
      const target=all.filter({hasText:choose}).last();
      if(await target.count()){
        await target.click();break;
      }
    }
    if(!labels.length || (i>0 && previous===options.size))break;
    const tail=all.filter({hasText:/\S/}).last();
    await tail.hover();await frame.page().mouse.wheel(0,125);
    await frame.page().waitForTimeout(350);
  }
  await frame.locator('body').press('Escape').catch(()=>{});
  await frame.page().waitForTimeout(900);
  const selected=(await visual.innerText()).trim();
  if(choose)assert(choose.test(selected),label+' selection: '+selected+'; options: '+[...options].join(', '));
  return {selected,options:[...options].sort()};
}

(async()=>{
  const [out]=process.argv.slice(2);
  const b=await webkit.launch();
  try{
    const p=await b.newPage({viewport:{width:1440,height:960}});
    await p.goto('https://cruscotti.regione.liguria.it/aria',{waitUntil:'domcontentloaded'});
    const frame=p.frameLocator('iframe').first();
    const menu=frame.getByText('Estrazione dati orari e giornalieri',{exact:true}).first();
    await menu.waitFor({timeout:110000});await menu.click();
    await frame.getByText('Parametro',{exact:true}).first().waitFor({timeout:90000});
    const f=p.frames().find(x=>x.url().includes('/powerbi/?'));
    const year=await dropdown(f,'Anno',/2024/);
    await dropdown(f,'Comune',/CAIRO MONTENOTTE/i);
    const station=await dropdown(f,'Stazione',/MAZZUCCA/i);
    const parameter=await dropdown(f,'Parametro');
    const parameters = parameter.options.filter(name => !['Select all','Seleziona tutto'].includes(name));
    assert(parameters.includes('NO2') && parameters.includes('PM10beta'), JSON.stringify(parameters));
    const document = {provider:'Regione Liguria, SIRAL',url:p.url(),year:year.selected,station:station.selected,
      parameters,checked_utc:new Date().toISOString(),
      scope:'Options visible in the public historical air-quality dashboard for this station and year; the station wind sensors are documented separately.',
      dashboard_guide:'https://www.arpal.liguria.it/files/ARIA/consultazione_dati_qualit%C3%A0_aria.pdf#page=1',
      rolling_wind_feed_documentation:'https://opas.isprambiente.it/ws/',
      anemometer_evidence:'https://pm2024.iasaerosol.it/wp-content/uploads/2024/06/BiancaVallarino_29_5_24_PM2024.pdf#page=6'};
    await fs.writeFile(out,JSON.stringify(document,null,2)+'\n');
    console.log(JSON.stringify({year:year.selected,station:station.selected,parameters:parameter.options}));
  }finally{await b.close();}
})().catch(err=>{console.error(err.message);process.exit(1)});

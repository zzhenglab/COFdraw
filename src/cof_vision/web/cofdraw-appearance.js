/* An appearance travels between structures without transporting a recipe or coordinates. */
"use strict";
(()=>{
  const studio=window.COFdrawStudio, $=id=>document.getElementById(id);
  const file=$('appearance-file');
  const controls={representation:'viewer-mode',color:'viewer-color',palette:'viewer-palette',
    finish:'viewer-finish',carbon:'viewer-carbon'};
  const tones=['style_default','silver','graphite','warm'];
  let destination;
  function read(scope){
    const state=studio.state,spec=state.library.style_controls;
    const options={...spec.defaults?.[state.style],...state.resolvedStyleOptions,...state.styleOptions,...(scope==='viewer'&&$('viewer-palette').value==='drawing'?window.COFdrawScience.appearanceInk:null)};
    const ink={palette:options.palette||'classic',element_scheme:options.element_scheme||'style_default',
      sphere_coloring:options.sphere_coloring||'style_default',sphere_finish:options.sphere_finish||'studio',carbon_tone:options.carbon_tone||'style_default'};
    if(options.custom_palette)ink.custom_palette=[...options.custom_palette];
    const view=Object.fromEntries(Object.entries(controls).map(([key,id])=>[key,$(id).value]));
    view.perspective=Number($('camera-perspective').value);view.fade=Number($('camera-fade').value);
    if(scope==='drawing'){
      Object.assign(view,{representation:'spacefill',palette:'drawing',finish:ink.sphere_finish,
        carbon:ink.carbon_tone==='style_default'?'':ink.carbon_tone,
        color:ink.sphere_coloring!=='style_default'?ink.sphere_coloring:state.style!=='molecular_spheres'&&(ink.custom_palette||state.styleOptions.palette)?'component':'element'});
    }else{
      Object.assign(ink,{sphere_coloring:view.color==='component'?'component':'element',sphere_finish:view.finish,carbon_tone:view.carbon||'style_default'});
      if(view.palette!=='drawing'){
        if(spec.palette_colors[view.palette]){
          ink.palette=view.palette;delete ink.custom_palette;
        }else{
          ink.custom_palette=window.COFdrawScience.groupPalette(view.palette).slice(0,8);
        }
        ink.element_scheme=spec.element_colors[view.palette]?view.palette:
          ({cpk:'conventional',contrast:'deep_ink',petal:'jewel',mineral:'sea_glass',soft:'style_default'})[view.palette]||'style_default';
      }
    }
    const style=scope==='viewer'&&['spacefill','halfspace','ballstick','envelope','depthmixed','mixed'].includes(view.representation)?
      'molecular_spheres':state.style;
    return {format:'cofdraw-appearance',version:1,style,ink,view};
  }
  function validate(record){
    if(record?.format!=='cofdraw-appearance'||record.version!==1)throw Error('Choose a COFdraw appearance JSON file.');
    const spec=studio.state.library.style_controls,{ink,view}=record;
    const validSelect=(id,v)=>Array.from($(id).options).some(o=>o.value===v);
    if(!ink||!view||!spec.palettes.includes(ink.palette)||!spec.element_schemes.includes(ink.element_scheme)||
        !['element','component','style_default'].includes(ink.sphere_coloring||'style_default')||!tones.includes(ink.carbon_tone)||!validSelect('viewer-finish',ink.sphere_finish))throw Error('Unsupported drawing colors or finish.');
    if(ink.custom_palette!==undefined&&!(Array.isArray(ink.custom_palette)&&ink.custom_palette.length>=2&&
      ink.custom_palette.length<=8&&ink.custom_palette.every(c=>typeof c==='string'&&/^#[a-f0-9]{6}$/i.test(c))))throw Error('Invalid custom palette.');
    if(!Object.entries(controls).every(([key,id])=>validSelect(id,view[key]))||
        ![view.perspective,view.fade].every(v=>Number.isFinite(v)&&v>=0&&v<=100))throw Error('Unsupported 3D appearance.');
    return {palette:ink.palette,element_scheme:ink.element_scheme,sphere_finish:ink.sphere_finish,
      carbon_tone:ink.carbon_tone,sphere_coloring:ink.sphere_coloring||'style_default',...(ink.custom_palette?{custom_palette:ink.custom_palette}:{})};
  }
  function drawingIdle(){
    if(!studio.state.busy)return Promise.resolve();
    return new Promise(resolve=>{
      function check(){
        if(studio.state.busy)return;
        window.removeEventListener('cofdraw:state',check);resolve();
      }
      window.addEventListener('cofdraw:state',check);check();
    });
  }
  async function apply(record){
    const ink=validate(record),state=studio.state,crystal=window.COFdrawCrystalDesign;
    if(destination==='drawing'){
      await drawingIdle();
      if(!crystal?.active&&(state.inputsDirty||state.jsonPending))throw Error('Apply your drawing edits before loading an appearance.');
    }
    // Keep local layout options and replace only the transferable ink and lighting.
    const options={...state.styleOptions,...ink};
    if(!ink.custom_palette)delete options.custom_palette;
    const styles=crystal?.active?crystal.styles:state.library.styles;
    const style=styles.some(s=>s.id===record.style)?record.style:(crystal?.active?'reticular_blocks':'red_blue');
    if(destination==='drawing'){
      state.style=style;state.styleOptions=options;state.resolvedStyleOptions={};state.seed=null;
      studio.refreshStyles();
      if(crystal?.active)await crystal.redraw();
      else if(state.recipe){
        state.dirty=true;await studio.render();
        if(state.dirty||state.result?.audit?.drawing_style?.id!==style)throw Error('The selected drawing could not be rendered with this appearance.');
      }
    }else{
      // Drawing-palette mode reads this override for this model without marking the 2D drawing dirty.
      window.COFdrawScience.setAppearanceInk(ink);
      window.dispatchEvent(new Event('cofdraw:atomic-view'));
      for(const [key,id] of Object.entries(controls)){
        if(key==='representation'&&window.COFdrawScience.viewer.model?.representation==='building_block_net')continue;
        $(id).value=record.view[key];$(id).dispatchEvent(new Event('change'));
      }
      for(const [id,value] of [['camera-perspective',record.view.perspective],['camera-fade',record.view.fade]]){
        $(id).value=value;$(id).dispatchEvent(new Event('input'));
      }
    }
    feedback('Appearance applied.');
  }
  function feedback(message,error=false){
    if(destination==='viewer')window.COFdrawScience.status(message,error);else studio.notice(message,error);
  }
  for(const scope of ['drawing','viewer']){
    $(scope+'-save-look').onclick=async()=>{
      destination=scope;
      try{await studio.saveText('COFdraw-appearance.json',JSON.stringify(read(scope),null,2));}
      catch(error){feedback(error.message,true);}
    };
    $(scope+'-load-look').onclick=()=>{destination=scope;file.value='';file.click();};
  }
  file.onchange=async()=>{
    try{const selected=file.files[0];if(!selected)return;
      if(selected.size>32768)throw Error('Choose a small COFdraw appearance file.');
      await apply(JSON.parse(await selected.text()));
    }catch(error){feedback(error.message,true);}
  };
})();

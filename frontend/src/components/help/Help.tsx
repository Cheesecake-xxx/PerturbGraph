import {useEffect,useId,useLayoutEffect,useRef,useState} from 'react';
import {createPortal} from 'react-dom';
import {CircleHelp} from 'lucide-react';
import {useLanguage} from '../../i18n';
import copy from './help-copy.json';
export type HelpTopic=keyof typeof copy;

/** Render in a portal so panels, tables and the WebGL container cannot clip the explanation. */
export default function Help({topic,label}:{topic:HelpTopic;label:string}){
 const {language,t}=useLanguage();
 const id=useId(),trigger=useRef<HTMLButtonElement>(null),bubble=useRef<HTMLDivElement>(null);
 const [open,setOpen]=useState(false),[pinned,setPinned]=useState(false);
 const [position,setPosition]=useState({left:12,top:12});
 const closeTimer=useRef<ReturnType<typeof setTimeout>|undefined>(undefined);
 const clear=()=>clearTimeout(closeTimer.current);
 const close=()=>{clear();setOpen(false);setPinned(false)};
 const leave=()=>{clear();if(!pinned&&document.activeElement!==trigger.current)closeTimer.current=setTimeout(()=>setOpen(false),150)};
 useEffect(()=>()=>clearTimeout(closeTimer.current),[]);
 useLayoutEffect(()=>{
  if(!open)return;
  const place=()=>{
   const anchor=trigger.current?.getBoundingClientRect(),panel=bubble.current?.getBoundingClientRect();
   if(!anchor||!panel)return;
   const left=Math.max(12,Math.min(anchor.left,window.innerWidth-panel.width-12));
   const below=anchor.bottom+8;
   const top=below+panel.height<=window.innerHeight-12?below:Math.max(12,anchor.top-panel.height-8);
   setPosition({left,top});
  };
  place();window.addEventListener('resize',place);window.addEventListener('scroll',place,true);
  return()=>{window.removeEventListener('resize',place);window.removeEventListener('scroll',place,true)};
 },[open,language,topic]);
 useEffect(()=>{
  if(!open)return;
  const keyboard=(event:KeyboardEvent)=>{if(event.key==='Escape'){event.stopPropagation();close()}};
  const outside=(event:PointerEvent)=>{if(!trigger.current?.contains(event.target as Node)&&!bubble.current?.contains(event.target as Node))close()};
  document.addEventListener('keydown',keyboard);document.addEventListener('pointerdown',outside);
  return()=>{document.removeEventListener('keydown',keyboard);document.removeEventListener('pointerdown',outside)};
 },[open]);
 return <><button ref={trigger} type="button" className="help-trigger"
  aria-label={t('Explain {label}',{label:t(label)})} aria-describedby={open?id:undefined} aria-expanded={open}
  onMouseEnter={()=>{clear();setOpen(true)}} onMouseLeave={leave}
  onFocus={()=>{clear();setOpen(true)}} onBlur={()=>{if(!pinned)close()}}
  onClick={event=>{event.preventDefault();event.stopPropagation();clear();if(pinned)close();else{setPinned(true);setOpen(true)}}}>
  <CircleHelp size={15} aria-hidden="true"/>
 </button>{open&&createPortal(<div ref={bubble} id={id} role="tooltip" className="help-tooltip" style={position}
  onMouseEnter={clear} onMouseLeave={leave}>
  <strong>{t(label)}</strong><p>{copy[topic][language]}</p>
  <small>{t('Hover or focus to read · Click to keep open · Esc to close')}</small>
 </div>,document.body)}</>;
}

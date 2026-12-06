import {createContext,useContext,useEffect,useState,type ReactNode} from 'react';
import zh from './zh.json';
export type Language='en'|'zh';
export const LANGUAGE_KEY='perturbgraph-language';
export function translate(language:Language,key:string,values:Record<string,string|number>={}){
 const text=language==='zh'?(zh as Record<string,string>)[key]??key:key;
 return text.replace(/\{(\w+)\}/g,(match,name)=>String(values[name]??match));
}
function savedLanguage():Language{try{return localStorage.getItem(LANGUAGE_KEY)==='zh'?'zh':'en'}catch{return 'en'}}
const Context=createContext<{language:Language;setLanguage:(value:Language)=>void}>({language:'en',setLanguage:()=>{}});
export function LanguageProvider({children}:{children:ReactNode}){
 const [language,setLanguage]=useState<Language>(savedLanguage);
 useEffect(()=>{document.documentElement.lang=language==='zh'?'zh-CN':'en';document.title=language==='zh'?'PerturbGraph · 虚拟细胞工作室':'PerturbGraph · Virtual Cell Studio';try{localStorage.setItem(LANGUAGE_KEY,language)}catch{/* Storage may be disabled; switching still works. */}},[language]);
 return <Context.Provider value={{language,setLanguage}}>{children}</Context.Provider>;
}
export function useLanguage(){const value=useContext(Context);return {...value,t:(key:string,values?:Record<string,string|number>)=>translate(value.language,key,values)}}
export function LanguageSwitch(){const {language,setLanguage}=useLanguage();return <label className="language-switch"><span>语言 / Language</span><select aria-label="语言 / Language" value={language} onChange={event=>setLanguage(event.target.value as Language)}><option value="en">English</option><option value="zh">中文</option></select></label>}

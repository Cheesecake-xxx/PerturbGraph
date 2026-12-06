import type {Gene,Detail,Network,Health,Prediction,Model,Performance,Explanation,Neighbors} from '../types/api';
const BASE=(import.meta.env.VITE_API_BASE_URL||'http://127.0.0.1:8000').replace(/\/$/,'');
export async function request<T>(path:string,body?:unknown):Promise<T>{
 const control=new AbortController();const timer=setTimeout(()=>control.abort(),30000);
 try{const response=await fetch(BASE+path,{signal:control.signal,method:body?'POST':'GET',headers:body?{'Content-Type':'application/json'}:undefined,body:body?JSON.stringify(body):undefined});
 if(!response.ok){let message=`HTTP ${response.status}`;try{const data=await response.json();message=typeof data.detail==='string'?data.detail:JSON.stringify(data.detail)}catch{}throw Error(message)}return await response.json();
 }catch(error){if(error instanceof DOMException&&error.name==='AbortError')throw Error('Request timed out; check the CPU service.');throw error}finally{clearTimeout(timer)}
}
let networkPromise:Promise<Network>|undefined;
export const api={health:()=>request<Health>('/health'),network:()=>networkPromise??(networkPromise=request<Network>('/api/network').catch(e=>{networkPromise=undefined;throw e})),
 search:(q:string,page=1)=>request<{items:Gene[];total:number;page:number;page_size:number}>(`/api/genes?query=${encodeURIComponent(q)}&page=${page}&page_size=12`),
 gene:(id:string)=>request<Detail>(`/api/genes/${encodeURIComponent(id)}`),neighbors:(id:string)=>request<Neighbors>(`/api/network/${encodeURIComponent(id)}/neighbors`),
 predict:(body:unknown)=>request<Prediction>('/api/predict',body),models:()=>request<{items:Model[];deployment_note:string}>('/api/models'),
 performance:()=>request<{records:Performance[];source:string;note:string}>('/api/reports/performance'),explain:(id:string)=>request<Explanation>(`/api/explanations/${encodeURIComponent(id)}`)};

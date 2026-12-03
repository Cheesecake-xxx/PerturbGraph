import {describe,it,expect} from 'vitest';import {layout,histogram,csv,rows} from './results';import type {Network,Prediction} from '../types/api';
describe('Deterministic layout and lossless response handling',()=>{
 it('creates exactly 2000 repeatable finite coordinates',()=>{const a=layout(2000);expect(a).toEqual(layout(2000));expect(a).toHaveLength(2000);expect(a.flat().every(Number.isFinite)).toBe(true);expect(new Set(a.map(v=>v.join(','))).size).toBe(2000)});
 it('preserves histogram population including constant vectors and endpoints',()=>{for(const values of [[-.5,0,.5,1],Array(2000).fill(.1)])expect(histogram(values).counts.reduce((a,b)=>a+b,0)).toBe(values.length)});
 it('keeps input order and exact values when exporting',()=>{const prediction={gene_ids:['g2','g1'],response:[-.1234567890123,.4444444444444]} as Prediction;const network={nodes:[{gene_id:'g1',symbol:'A"B'},{gene_id:'g2',symbol:'TEST'}]} as Network;expect(rows(prediction,network)[0].gene_id).toBe('g2');const data=csv(prediction,network);expect(data).toContain('-0.1234567890123');expect(data).toContain('"A""B"');expect(data.indexOf('g2')).toBeLessThan(data.indexOf('g1'))});
});

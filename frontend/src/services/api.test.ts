import {it,expect,vi,afterEach} from 'vitest';import {request} from './api';
afterEach(()=>vi.unstubAllGlobals());
it('surfaces backend error details',async()=>{vi.stubGlobal('fetch',vi.fn().mockResolvedValue({ok:false,status:404,json:async()=>({detail:'Outside fixed panel'})}));await expect(request('/api/genes/MISSING')).rejects.toThrow('Outside fixed panel')});
it('surfaces unavailable services',async()=>{vi.stubGlobal('fetch',vi.fn().mockRejectedValue(new TypeError('Failed to fetch')));await expect(request('/health')).rejects.toThrow('Failed to fetch')});
it('uses JSON POST with original prediction request',async()=>{const fetch=vi.fn().mockResolvedValue({ok:true,json:async()=>({ok:true})});vi.stubGlobal('fetch',fetch);await request('/api/predict',{target_gene:'ARID1A'});expect(fetch.mock.calls[0][1].method).toBe('POST');expect(JSON.parse(fetch.mock.calls[0][1].body)).toEqual({target_gene:'ARID1A'})});

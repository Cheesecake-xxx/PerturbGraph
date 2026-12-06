import {defineConfig} from '@playwright/test';
export default defineConfig({testDir:'e2e-stage11',workers:1,timeout:90000,use:{baseURL:'http://127.0.0.1:5173',channel:'msedge',headless:true,viewport:{width:1440,height:1000},launchOptions:{args:['--enable-unsafe-swiftshader']}},reporter:[['list'],['json',{outputFile:'../reports/stage11/browser-results.json'}]]});

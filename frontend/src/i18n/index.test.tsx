// @vitest-environment jsdom
import {afterEach,expect,it} from 'vitest';
import {cleanup,fireEvent,render,screen} from '@testing-library/react';
import {LanguageProvider,LanguageSwitch,useLanguage,translate,LANGUAGE_KEY} from './index';
function Label(){const {t}=useLanguage();return <h1>{t('Gene Network')}</h1>}
afterEach(()=>{cleanup();localStorage.clear()});
it('switches globally and restores the persisted language on remount',()=>{
 const view=render(<LanguageProvider><LanguageSwitch/><Label/></LanguageProvider>);
 expect(screen.getByRole('heading').textContent).toBe('Gene Network');
 fireEvent.change(screen.getByLabelText('语言 / Language'),{target:{value:'zh'}});
 expect(screen.getByRole('heading').textContent).toBe('基因网络');
 expect(localStorage.getItem(LANGUAGE_KEY)).toBe('zh');expect(document.documentElement.lang).toBe('zh-CN');
 view.unmount();render(<LanguageProvider><LanguageSwitch/><Label/></LanguageProvider>);
 expect(screen.getByRole('heading').textContent).toBe('基因网络');
 fireEvent.change(screen.getByLabelText('语言 / Language'),{target:{value:'en'}});
 expect(document.documentElement.lang).toBe('en');expect(screen.getByRole('heading').textContent).toBe('Gene Network');
});
it('interpolates counts and preserves gene identifiers and unknown raw text',()=>{
 expect(translate('zh','{count} neighbors',{count:12})).toBe('12 个邻居');
 expect(translate('en','{count} neighbors',{count:12})).toBe('12 neighbors');
 expect(translate('zh','ENSG00000103241')).toBe('ENSG00000103241');
});
it('uses English if the saved preference is invalid',()=>{
 localStorage.setItem(LANGUAGE_KEY,'unsupported');render(<LanguageProvider><Label/></LanguageProvider>);
 expect(screen.getByRole('heading').textContent).toBe('Gene Network');
});


// @vitest-environment jsdom
import {afterEach,expect,it} from 'vitest';
import {cleanup,fireEvent,render,screen} from '@testing-library/react';
import {LanguageProvider,LanguageSwitch} from '../../i18n';
import Help from './Help';
afterEach(()=>{cleanup();localStorage.clear()});
it('opens an associated portal tooltip on hover and updates its explanation language',()=>{
 render(<LanguageProvider><LanguageSwitch/><Help topic="mae" label="MAE"/></LanguageProvider>);
 const trigger=screen.getByRole('button',{name:'Explain MAE'});fireEvent.mouseEnter(trigger);
 const tip=screen.getByRole('tooltip');expect(trigger.getAttribute('aria-describedby')).toBe(tip.id);expect(tip.textContent).toContain('Smaller is better');
 fireEvent.change(screen.getByLabelText('语言 / Language'),{target:{value:'zh'}});
 expect(screen.getByRole('tooltip').textContent).toContain('越小越好');
 fireEvent.keyDown(document,{key:'Escape'});expect(screen.queryByRole('tooltip')).toBeNull();
});
it('supports keyboard focus and touch-style click, outside dismissal and reopening',()=>{
 render(<LanguageProvider><Help topic="response" label="predicted response"/></LanguageProvider>);
 const trigger=screen.getByRole('button');fireEvent.focus(trigger);expect(screen.getByRole('tooltip')).toBeTruthy();fireEvent.blur(trigger);expect(screen.queryByRole('tooltip')).toBeNull();
 fireEvent.click(trigger);fireEvent.blur(trigger);expect(screen.getByRole('tooltip')).toBeTruthy();
 fireEvent.pointerDown(document.body);expect(screen.queryByRole('tooltip')).toBeNull();
 fireEvent.click(trigger);expect(screen.getByRole('tooltip')).toBeTruthy();fireEvent.click(trigger);expect(screen.queryByRole('tooltip')).toBeNull();
});
it('does not trigger the parent action when help is clicked',()=>{
 render(<LanguageProvider><details open><summary>Features <Help topic="features" label="19 control-derived features"/></summary><p>Feature values</p></details></LanguageProvider>);
 fireEvent.click(screen.getByRole('button'));expect(document.querySelector('details')?.open).toBe(true);expect(screen.getByRole('tooltip').textContent).toContain('19 input values');
});

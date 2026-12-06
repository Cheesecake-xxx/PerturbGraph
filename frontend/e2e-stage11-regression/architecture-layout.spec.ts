import {test,expect} from '@playwright/test';
test('architecture help controls stay compact and explain the model',async({page})=>{
 await page.goto('/#AI%20Model%20Center');await expect(page.getByRole('heading',{name:'AI Model Center'})).toBeVisible();
 const control=page.locator('.architecture-step .help-trigger').first();const box=await control.boundingBox();expect(box!.width).toBeLessThanOrEqual(30);expect(box!.height).toBeLessThanOrEqual(30);await control.hover();await expect(page.getByRole('tooltip')).toBeVisible();
});

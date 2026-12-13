import { defineConfig } from 'vitepress'

function locale(zh) {
  const path = zh ? '/realspace/zh/' : '/realspace/en/'
  const link = (slug, cn, en) => ({ text: zh ? cn : en, link: path + slug })
  return {
    lang: zh ? 'zh-CN' : 'en',
    themeConfig: {
      nav: [link('', '实空间', 'Real space'), link('reference/api/', '接口', 'API')],
      sidebar: [
        link('getting_started/', '氢分子的两种表象', 'H₂ in two representations'),
        link('guide/cloud/', '高斯云与热迹', 'Gaussian clouds and traces'),
        link('guide/bridges/', '库仑桥与闭环', 'Bridges and loops'),
        link('guide/forces/', '力估计', 'Force estimators'),
        link('reference/validation/', '数值验证', 'Validation'),
        link('reference/api/', 'API 参考', 'API reference')
      ]
    }
  }
}

export default defineConfig({
  title: 'OpathRealSpace.jl',
  markdown: { math: true },
  locales: {
    root: { ...locale(true) },
    'realspace/en': { ...locale(false) }
  },
  themeConfig: { search: { provider: 'local' } }
})

import { h } from "vue"
import Language from "./Language.vue"
import DefaultTheme from 'vitepress/theme'
import ApiFilter from './ApiFilter.vue'
import CloudFigure from './CloudFigure.vue'
import './style.css'

export default {
  extends: DefaultTheme,
  Layout: () => h(DefaultTheme.Layout, null, { "nav-bar-content-after": () => h(Language) }),
  enhanceApp({ app }) {
    app.component('ApiFilter', ApiFilter)
    app.component('CloudFigure', CloudFigure)
  }
}

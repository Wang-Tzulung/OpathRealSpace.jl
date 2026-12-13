<script setup>
import { computed, onMounted, onUnmounted, ref } from 'vue'
import { useData } from 'vitepress'
const { lang } = useData()
const zh = computed(() => lang.value.startsWith('zh'))
const bar = ref(null)
const query = ref('')
const count = ref(0)
const expanded = ref(false)
let entries = []
function filter() {
  const key = query.value.trim().toLowerCase()
  for (const el of entries) {
    el.hidden = !el.textContent.toLowerCase().includes(key)
  }
  count.value = entries.filter(el => !el.hidden).length
  for (const h of bar.value.parentElement.querySelectorAll('h2')) {
    let sibling = h.nextElementSibling
    while (sibling?.hidden) sibling = sibling.nextElementSibling
    h.hidden = !sibling?.matches('details')
  }
}
function toggle(){
  expanded.value = !expanded.value
  for (const el of entries) el.open = expanded.value
}
function reveal() {
  const id = decodeURIComponent(location.hash.slice(1))
  const entry = entries.find(el => el.id === id)
  if (!entry) return
  if (entry.hidden) { query.value = ''; filter() }
  entry.open = true
  entry.scrollIntoView({block:'start'})
}
onMounted(() => {
  entries = [...bar.value.parentElement.querySelectorAll('details.entry')]
  filter()
  reveal()
  window.addEventListener('hashchange', reveal)
})
onUnmounted(() => window.removeEventListener('hashchange', reveal))
</script>
<template>
  <div ref="bar" class="api-tools">
    <input type="search" v-model="query" @input="filter" :aria-label="zh?'筛选 API':'Filter API'"
      :placeholder="zh?'检索函数、类型或参数':'Find a function, type or argument'" />
    <span aria-live="polite">{{ count }} {{ zh?'项':'entries' }}</span>
    <button @click="toggle">{{ expanded ? (zh?'全部收起':'Collapse all') : (zh?'全部展开':'Expand all') }}</button>
  </div>
</template>
<style scoped>
.api-tools {display:flex; align-items:center; gap:12px; flex-wrap:wrap; font-size:14px; color:var(--vp-c-text-2)}
input { background:var(--vp-c-bg-soft); border:1px solid var(--vp-c-divider); border-radius:10px; padding:10px 12px; flex:1; min-width:180px }
input:focus { border-color:var(--vp-c-brand-1) }
button { color:var(--vp-c-brand-1) }
</style>

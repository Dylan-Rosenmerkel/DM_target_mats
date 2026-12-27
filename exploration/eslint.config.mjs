/* What is checked in the JavaScript of the page. In this folder: npm install, then npm run check (or npm run format). */
import js from '@eslint/js';
import globals from 'globals';

export default [
  js.configs.recommended,
  {
    rules: {
      /* mistakes */
      eqeqeq: ['error', 'always', { null: 'ignore' }],
      'consistent-return': 'error',
      'no-shadow': 'error',
      'no-unused-expressions': ['error', { allowShortCircuit: true, allowTernary: true }],
      'no-unused-vars': ['error', { args: 'after-used', caughtErrors: 'none' }],
      'no-use-before-define': ['error', { functions: false, classes: false, variables: false }],
      /* one way to write a thing */
      'no-else-return': 'error',
      'no-var': 'error',
      'object-shorthand': 'error',
      'one-var': ['error', 'never'],
      'prefer-const': 'error',
      /* limits: what is larger is several things and should be taken apart */
      complexity: ['error', 30],
      'max-depth': ['error', 5],
      'max-lines-per-function': ['error', { max: 200, skipComments: true, skipBlankLines: true }],
      'max-params': ['error', 6],
    },
  },
  { files: ['dft_studio/studio/static/js/*.js'], languageOptions: { globals: globals.browser } },
  {
    files: ['**/*.cjs'],
    languageOptions: { sourceType: 'commonjs', globals: { ...globals.node, ...globals.browser } },
  },
  /* tests call the page's own functions in code that runs in the browser */
  { files: ['dft_studio/tests/*.cjs'], rules: { 'no-undef': 'off' } },
];

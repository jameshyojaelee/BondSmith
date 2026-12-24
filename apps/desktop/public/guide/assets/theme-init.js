(function () {
  try {
    var saved =
      localStorage.getItem('bondsmith:theme') ||
      localStorage.getItem('bondsmith:guide-theme');
    if (saved === 'dark' || saved === 'light') {
      document.documentElement.setAttribute('data-theme', saved);
    }
  } catch (_) {}
})();

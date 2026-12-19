// VGenes website scripts. Plain JavaScript, no libraries.
(function () {
  "use strict";

  // Mobile navigation toggle
  function initNav() {
    var toggle = document.querySelector(".nav-toggle");
    var nav = document.querySelector(".nav");
    if (!toggle || !nav) return;
    toggle.addEventListener("click", function () {
      var open = nav.classList.toggle("open");
      toggle.setAttribute("aria-expanded", open ? "true" : "false");
    });
  }

  // Highlight the download card for the visitor's operating system
  function detectOS() {
    var ua = navigator.userAgent || "";
    var platform = (navigator.userAgentData && navigator.userAgentData.platform) || navigator.platform || "";
    if (/Mac|iPhone|iPad/i.test(platform) || /Mac OS X/i.test(ua)) return "mac";
    if (/Win/i.test(platform) || /Windows/i.test(ua)) return "windows";
    return null;
  }

  function initOS() {
    var os = detectOS();
    if (!os) return;
    document.querySelectorAll('[data-os-card="' + os + '"]').forEach(function (card) {
      card.classList.add("recommended");
    });
    var tab = document.querySelector('.tabs__btn[data-tab="' + os + '"]');
    if (tab) tab.click();
  }

  // After a download starts, show the "next steps" box that points to troubleshooting
  function initDownloads() {
    var next = document.getElementById("next-steps");
    document.querySelectorAll("a.js-download").forEach(function (link) {
      link.addEventListener("click", function () {
        if (!next) return;
        next.hidden = false;
        setTimeout(function () {
          next.scrollIntoView({ behavior: "smooth", block: "center" });
        }, 150);
      });
    });
  }

  // Copy buttons on code blocks
  function initCopy() {
    document.querySelectorAll(".code[data-copy] pre").forEach(function (pre) {
      var btn = document.createElement("button");
      btn.type = "button";
      btn.className = "copy-btn";
      btn.textContent = "Copy";
      btn.addEventListener("click", function () {
        var text = pre.innerText.trim();
        var done = function () {
          btn.textContent = "Copied!";
          btn.classList.add("copied");
          setTimeout(function () {
            btn.textContent = "Copy";
            btn.classList.remove("copied");
          }, 1800);
        };
        if (navigator.clipboard && navigator.clipboard.writeText) {
          navigator.clipboard.writeText(text).then(done, function () {});
        } else {
          var ta = document.createElement("textarea");
          ta.value = text;
          document.body.appendChild(ta);
          ta.select();
          try {
            document.execCommand("copy");
            done();
          } catch (e) {}
          document.body.removeChild(ta);
        }
      });
      pre.parentNode.appendChild(btn);
    });
  }

  // Tabs
  function initTabs() {
    document.querySelectorAll(".tabs").forEach(function (tabs) {
      var buttons = tabs.querySelectorAll(".tabs__btn");
      buttons.forEach(function (btn) {
        btn.addEventListener("click", function () {
          buttons.forEach(function (b) {
            var selected = b === btn;
            b.setAttribute("aria-selected", selected ? "true" : "false");
            var panel = document.getElementById(b.getAttribute("aria-controls"));
            if (panel) panel.hidden = !selected;
          });
        });
      });
    });
  }

  // Click a screenshot to enlarge it
  function initLightbox() {
    var shots = document.querySelectorAll("img.shot");
    if (!shots.length) return;
    var box = document.createElement("div");
    box.className = "lightbox";
    box.setAttribute("role", "dialog");
    box.setAttribute("aria-label", "Enlarged image");
    var big = document.createElement("img");
    big.alt = "";
    box.appendChild(big);
    document.body.appendChild(box);
    var close = function () {
      box.classList.remove("open");
    };
    box.addEventListener("click", close);
    document.addEventListener("keydown", function (e) {
      if (e.key === "Escape") close();
    });
    shots.forEach(function (img) {
      img.addEventListener("click", function () {
        big.src = img.currentSrc || img.src;
        big.alt = img.alt;
        box.classList.add("open");
      });
    });
  }

  // Highlight the current section in the tutorial table of contents
  function initScrollSpy() {
    var links = document.querySelectorAll(".toc a[href^='#']");
    if (!links.length || !("IntersectionObserver" in window)) return;
    var map = {};
    links.forEach(function (a) {
      map[a.getAttribute("href").slice(1)] = a;
    });
    var observer = new IntersectionObserver(
      function (entries) {
        entries.forEach(function (entry) {
          if (!entry.isIntersecting) return;
          links.forEach(function (a) {
            a.classList.remove("active");
          });
          var link = map[entry.target.id];
          if (link) link.classList.add("active");
        });
      },
      { rootMargin: "-90px 0px -70% 0px" }
    );
    Object.keys(map).forEach(function (id) {
      var el = document.getElementById(id);
      if (el) observer.observe(el);
    });
  }

  // Light / dark theme switch (choice is remembered in localStorage)
  function initTheme() {
    var btn = document.querySelector(".theme-toggle");
    if (!btn) return;
    btn.addEventListener("click", function () {
      var root = document.documentElement;
      var next = root.getAttribute("data-theme") === "dark" ? "light" : "dark";
      root.setAttribute("data-theme", next);
      try {
        localStorage.setItem("vg-theme", next);
      } catch (e) {}
    });
  }

  function init() {
    initTheme();
    initNav();
    initTabs();
    initOS();
    initDownloads();
    initCopy();
    initLightbox();
    initScrollSpy();
  }

  if (document.readyState === "loading") {
    document.addEventListener("DOMContentLoaded", init);
  } else {
    init();
  }
})();

// Expand the Tutorials section of the sidebar on pages that are in no section (Home, Getting
// started, Troubleshooting, ...); on a page inside a section, the theme opens that section only
document.addEventListener("DOMContentLoaded", function () {
  if (document.querySelector(".docs-menu input.collapse-toggle:checked")) { return; }
  document.querySelectorAll(".docs-menu label.tocitem").forEach(function (label) {
    var text = label.querySelector(".docs-label");
    if (text && text.textContent.trim() === "Tutorials") {
      var input = document.getElementById(label.getAttribute("for"));
      if (input) { input.checked = true; }
    }
  });
});

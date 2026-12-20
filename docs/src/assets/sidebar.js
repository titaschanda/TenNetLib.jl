// Expand the Tutorials section of the sidebar by default; the other sections stay collapsed
document.addEventListener("DOMContentLoaded", function () {
  document.querySelectorAll(".docs-menu label.tocitem").forEach(function (label) {
    var text = label.querySelector(".docs-label");
    if (text && text.textContent.trim() === "Tutorials") {
      var input = document.getElementById(label.getAttribute("for"));
      if (input) { input.checked = true; }
    }
  });
});

const method = document.querySelector(".method-workbench");
const methodButtons = [...method.querySelectorAll("[data-method]")];

function selectStage(selected) {
  for (const button of methodButtons) {
    const active = button === selected;
    button.setAttribute("aria-pressed", String(active));
    document.getElementById(button.dataset.method).hidden = !active;
  }
}

for (const button of methodButtons) {
  button.setAttribute("aria-controls", button.dataset.method);
  button.addEventListener("click", () => selectStage(button));
}
selectStage(methodButtons[0]);
method.classList.add("method-ready");

const mobileMenu = document.querySelector(".mobile-nav");
mobileMenu.addEventListener("click", event => {
  if (event.target.closest("a")) mobileMenu.open = false;
});
document.addEventListener("keydown", event => {
  if (event.key === "Escape" && mobileMenu.open) {
    mobileMenu.open = false;
    mobileMenu.querySelector("summary").focus();
  }
});

const copyButton = document.querySelector("[data-copy]");
const code = document.getElementById(copyButton.dataset.copy);
const feedback = document.getElementById("feedback");
let resetCopy;

copyButton.addEventListener("click", async () => {
  let copied = false;
  try {
    await navigator.clipboard.writeText(code.textContent);
    copied = true;
  } catch {
    const range = document.createRange();
    range.selectNodeContents(code);
    const selection = window.getSelection();
    selection.removeAllRanges();
    selection.addRange(range);
  }
  const label = copyButton.querySelector("span");
  label.textContent = copied ? "Copied" : "Code selected";
  feedback.textContent = copied ? "R code copied." : "Code selected. Use your device’s copy command.";
  clearTimeout(resetCopy);
  resetCopy = setTimeout(() => {
    label.textContent = "Copy code";
    feedback.textContent = "";
  }, 2400);
});
document.documentElement.classList.add("copy-ready");
